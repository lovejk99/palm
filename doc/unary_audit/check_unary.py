"""Audit Appendix A and the implemented unary functions against official PURE5.

Run from any directory with conda run -n analysis python -B check_unary.py.
The source is the Linux/PURE5 content of Thermo-Calc's official pure5.zip.
No model files or simulation results are rewritten by this audit.
"""

import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NUMBER = r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?"
ENTRIES = (
    ("alpha_U", "PURE5funct_SEQ.TDB", "FUNCT GHSERUU", "G_U_alpha", 0),
    ("beta_U", "PURE5param.TDB", "PARAM G(TETRAGONAL_U,U)", "G_U_beta", 1),
    ("gamma_U", "PURE5funct_SEQ.TDB", "FUNCT GBCCUU", "G_U_gamma", 2),
    ("alpha_Zr", "PURE5funct_SEQ.TDB", "FUNCT GHSERZR", "G_Zr_alpha", 3),
    ("beta_Zr", "PURE5funct_SEQ.TDB", "FUNCT GBCCZR", "G_Zr_beta", 4),
)


def source_segments(filename, entry):
    text = (HERE / filename).read_text()
    match = re.search(re.escape(entry)+rf"\s+({NUMBER})\s+(.*?)!", text, re.S)
    if not match:
        raise ValueError(entry)
    lower = float(match[1])
    remaining = match[2]
    segments = []
    while remaining:
        found = re.match(rf"\s*(.*?);\s*({NUMBER})\s+([YN])(?:\s+|$)", remaining, re.S)
        if not found:
            raise ValueError(remaining)
        expression, upper, continuation = found.groups()
        segments.append((lower, float(upper), expression.strip()))
        if continuation == "N":
            return segments
        lower = float(upper)
        remaining = remaining[found.end():]
    raise ValueError(entry)


def calculate(expression, temperature):
    # Evaluate only numeric mathematical expressions after a strict token check.
    expression = expression.replace("\n", " ").replace("LN", "log").replace("^", "**")
    expression = expression.replace("if(", "choose(")
    identifiers = set(re.findall(r"\b[A-Za-z_]\w*", re.sub(NUMBER, " ", expression)))
    if not identifiers <= {"T", "log", "choose"}:
        raise ValueError(identifiers)
    return eval(expression, {"__builtins__": {}},
                {"T": temperature, "log": math.log,
                 "choose": lambda condition, yes, no: yes if condition else no})


def latex_expression(expression):
    expression = expression.replace(r"\,", "").replace(r"\times", "*")
    expression = expression.replace(r"\ln T", "log(T)")
    expression = re.sub(r"\^\{([^}]+)\}", r"**(\1)", expression)
    expression = re.sub(r"\^(\d+)", r"**\1", expression)
    expression = re.sub(r"(?<=[0-9)])(?=T|log)", "*", expression)
    expression = expression.replace("Tlog", "T*log")
    return expression


def bisect(function, left, right):
    for _ in range(60):
        middle = (left+right)/2
        if function(left)*function(middle) <= 0:
            right = middle
        else:
            left = middle
    return (left+right)/2


def main(output_dir=None):
    # A step may reuse this audit while keeping its generated files step-local.
    output_dir = HERE if output_dir is None else Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    spec = importlib.util.spec_from_file_location(
        "step1_1_energies", ROOT / "problem/uzr/p1_hirschhorn/step1_1_thermo/scripts/free_energies.py")
    energy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(energy)
    moose = (ROOT / "problem/uzr/p1_hirschhorn/step1_1_thermo/step1_1.i").read_text()
    appendix = (ROOT / "doc/Plan.md").read_text().split("## Appendix A:", 1)[1]
    table = [(line.split("|")[3].strip(), line.split("|")[4].strip().strip("$"))
             for line in appendix.splitlines()
             if line.startswith("|") and len(line.split("|")) >= 6
             and line.split("|")[4].strip().startswith("$")]
    assert len(table) == 8, len(table)
    functions, comparison = {}, []
    row_index = 0
    for phase, filename, entry, block, index in ENTRIES:
        segments = source_segments(filename, entry)
        functions[phase] = segments
        moose_expression = re.search(rf"\[{block}\].*?expression = '([^']+)'", moose, re.S)[1]
        for lower, upper, source in segments[:2 if index < 3 else 1]:
            # Evaluate three locations per branch, plus the two implementation
            # samples within the code's common 298.15 <= T < 2128 K domain.
            interval, formula = table[row_index]
            assert tuple(map(float, re.findall(NUMBER, interval))) == (lower, upper)
            plan_expression = latex_expression(formula)
            row_index += 1
            for temperature in (lower+(upper-lower)*0.1, (lower+upper)/2,
                                upper-(upper-lower)*0.1):
                direct = calculate(source, temperature)
                plan = calculate(plan_expression, temperature)
                comparison.append(dict(phase=phase, lower_K=lower, upper_K=upper,
                                       T_K=temperature, check="Plan_vs_source",
                                       error_J_mol=abs(plan-direct), passed=abs(plan-direct) < 1e-7))
            lo, hi = max(lower, 298.15), min(upper, 2128.0)
            for temperature in (lo+(hi-lo)*0.25, lo+(hi-lo)*0.75):
                direct = calculate(source, temperature)
                values = {"Python_vs_source": energy.unary_energies(temperature)[index],
                          "MOOSE_expression_vs_source": calculate(moose_expression, temperature)}
                for name, value in values.items():
                    comparison.append(dict(phase=phase, lower_K=lower, upper_K=upper,
                                           T_K=temperature, check=name,
                                           error_J_mol=abs(value-direct), passed=abs(value-direct) < 1e-7))

    def unary(phase, temperature):
        for lower, upper, expression in functions[phase]:
            if lower <= temperature < upper:
                return calculate(expression, temperature)
        raise ValueError((phase, temperature))

    crossings = {}
    for first, second, bracket in (("alpha_U", "beta_U", (940, 945)),
                                   ("beta_U", "gamma_U", (1040, 1055)),
                                   ("alpha_Zr", "beta_Zr", (1135, 1145))):
        crossings[first+"_to_"+second+"_K"] = bisect(
            lambda temperature: unary(second, temperature)-unary(first, temperature), *bracket)
    jumps = {phase: calculate(segments[1][2], segments[0][1])
                    -calculate(segments[0][2], segments[0][1])
             for phase, segments in functions.items() if phase.endswith("_U")}
    alpha = functions["alpha_U"]
    differences = [(900+i/100, abs(calculate(alpha[0][2], 900+i/100)
                                  -calculate(alpha[1][2], 900+i/100))) for i in range(12001)]
    maximum = max(differences, key=lambda item: item[1])
    summary = dict(source="Thermo-Calc pure5.zip, linux/PURE5, PURE5.1 (June 2010)",
                   downloaded_utc="2026-10-28", checks=len(comparison),
                   checks_passed=int(sum(row["passed"] for row in comparison)),
                   max_error_J_mol=float(max(row["error_J_mol"] for row in comparison)),
                   phase_crossings=crossings, branch_jumps_J_mol=jumps,
                   beta_minus_alpha_U_at_941_5_K_J_mol=unary("beta_U",941.5)-unary("alpha_U",941.5),
                   max_alpha_branch_difference_900_1020_K_J_mol=maximum[1],
                   max_alpha_branch_difference_at_K=maximum[0],
                   file_sha256={name: hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                                for name in ("pure5.zip", "PURE5setup.TDB", "PURE5param.TDB",
                                             "PURE5funct_SEQ.TDB")})
    with (output_dir / "coefficient_checks.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(comparison[0]))
        writer.writeheader(); writer.writerows(comparison)
    (output_dir / "audit_results.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))
    assert all(row["passed"] for row in comparison)
    return summary


if __name__ == "__main__":
    main()
