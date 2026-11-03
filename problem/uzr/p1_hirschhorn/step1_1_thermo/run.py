"""Run the minimal material checks, optionally re-verifying SGTE unary sources."""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True

import numpy as np

from free_energies import PHASES, evaluate

ROOT = Path(__file__).resolve().parent
POINTS = ((0.02, 900.0), (0.22, 950.0), (0.67, 1023.15))
UNARY_POINTS = ((0.22, 298.15), (0.22, 1223.0), (0.22, 2127.999)) + tuple(
    (0.22, breakpoint+offset)
    for breakpoint in (941.5, 955.0, 1049.0) for offset in (-0.001, 0.0, 0.001))


def write_rows(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def load_source_audit():
    spec = importlib.util.spec_from_file_location(
        "unary_source_audit", ROOT.parents[3] / "doc/unary_audit/check_unary.py")
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-unaries", action="store_true",
                        help="also check Appendix A and MOOSE unaries against PURE5, "
                             "including branch boundaries; write results/reverification/")
    args = parser.parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Run with: conda run --no-capture-output -n moose python -B run.py")
    output = ROOT / "results" / ("reverification" if args.verify_unaries else "")
    output.mkdir(parents=True, exist_ok=True)
    executable = ROOT.parents[3] / "palm-opt"
    rows, unary_rows = [], []
    points = POINTS
    if args.verify_unaries:
        audit = load_source_audit()
        source_summary = audit.main(output)
        points += UNARY_POINTS
        sources = [(phase, block, audit.source_segments(filename, entry))
                   for phase, filename, entry, block, _ in audit.ENTRIES]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    for index, (c, t) in enumerate(points, 1):
        base = (output / f"point_{index}").relative_to(ROOT).as_posix()
        command = [str(executable), "-i", "step1_1.i", f"c_value={c}", f"T_value={t}",
                   f"Outputs/file_base={base}", "--color", "off"]
        with (output / f"point_{index}.log").open("w") as log:
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=log,
                                    stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"MOOSE failed: inspect {base}.log")
        with (ROOT / f"{base}_values_0000.csv").open() as handle:
            values = list(csv.DictReader(handle))
        if len(values) != 1:
            raise SystemExit("Expected one sampled element")
        data = values[0]
        if args.verify_unaries:
            for phase, block, segments in sources:
                expression = next(expression for lower, upper, expression in segments
                                  if lower <= t < upper)
                direct = audit.calculate(expression, t)
                moose = float(data[block.replace("G_", "unary_", 1)])
                error = abs(moose-direct)
                unary_rows.append(dict(point=index, T_K=t, phase=phase,
                                       source_J_mol=direct, moose_J_mol=moose,
                                       absolute_error_J_mol=error, passed=error < 1e-7))
        point_rows = []
        for phase in PHASES:
            for quantity, direct in zip(("f", "dc", "dcc"), evaluate(phase, c, t)):
                moose = float(data[f"{phase}_{quantity}"])
                absolute = abs(moose-direct)
                passed = bool(np.isclose(moose, direct, rtol=1e-10, atol=1e-3))
                row = dict(point=index, c_Zr=c, T_K=t, phase=phase, quantity=quantity,
                           direct_J_m3=float(direct), moose_J_m3=moose,
                           absolute_error_J_m3=absolute,
                           relative_error=absolute/max(abs(direct), 1.0), passed=passed)
                rows.append(row)
                point_rows.append(row)
        count = sum(r["passed"] for r in point_rows)
        print(f"c={c}, T={t} K: {count}/15 comparisons passed", flush=True)
    write_rows(output / "comparison.csv", rows)
    print(f"Total: {sum(r['passed'] for r in rows)}/{len(rows)} comparisons passed")
    print(f"Maximum relative error: {max(r['relative_error'] for r in rows):.3e}")
    print(f"Full values: {(output / 'comparison.csv').relative_to(ROOT)}")
    if args.verify_unaries:
        write_rows(output / "unary_comparison.csv", unary_rows)
        paths = [ROOT.parents[3] / "doc/Plan.md", ROOT / "step1_1.i",
                 ROOT / "free_energies.py", ROOT / "run.py",
                 ROOT.parents[3] / "doc/unary_audit/check_unary.py"]
        summary = dict(
            verified_utc=datetime.now(timezone.utc).isoformat(),
            source_audit=source_summary,
            moose_unary_checks=len(unary_rows),
            moose_unary_passed=sum(r["passed"] for r in unary_rows),
            moose_unary_max_error_J_mol=max(r["absolute_error_J_mol"] for r in unary_rows),
            energy_derivative_checks=len(rows),
            energy_derivative_passed=sum(r["passed"] for r in rows),
            energy_derivative_max_error_J_m3=max(r["absolute_error_J_m3"] for r in rows),
            energy_derivative_max_relative_error=max(r["relative_error"] for r in rows),
            energy_derivative_tolerance=dict(rtol=1e-10, atol_J_m3=1e-3),
            unary_absolute_tolerance_J_mol=1e-7,
            points=[dict(c_Zr=c, T_K=t) for c, t in points],
            input_sha256={str(path.relative_to(ROOT.parents[3])):
                          hashlib.sha256(path.read_bytes()).hexdigest() for path in paths})
        (output / "verification_summary.json").write_text(json.dumps(summary, indent=2)+"\n")
        print(f"MOOSE unaries vs PURE5: {summary['moose_unary_passed']}/{len(unary_rows)} passed")
    if not all(r["passed"] for r in rows+unary_rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
