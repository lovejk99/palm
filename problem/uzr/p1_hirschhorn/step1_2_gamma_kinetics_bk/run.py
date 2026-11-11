"""Regenerate the gamma diffusion table and small material/source checks.

The main deliverable is results/diffusion_coefficients.csv. No fitting or PDE
solve is performed. Thermal sign checks are retained as a separate preview.
"""

import csv
import math
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True

from gamma_mobilities import PROPERTIES, UNITS, evaluate

ROOT = Path(__file__).resolve().parent
# Keep the original point numbers; add the Zr endpoint and Step 1.3 alloy end.
POINTS = ((0.22, 1100.0), (0.44, 974.0), (0.0, 1100.0),
          (1.0, 1100.0), (0.13, 1223.0))


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Run with: conda run --no-capture-output -n moose python -B run.py")
    output = ROOT / "results"
    output.mkdir(exist_ok=True)
    executable = ROOT.parents[3] / "palm-opt"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    comparison, signs, diffusion = [], [], []
    pure_u = None
    for index, (c, t) in enumerate(POINTS, 1):
        base = f"results/point_{index}"
        command = [str(executable), "-i", "step1_2.i", f"c_gamma_value={c}", f"T_value={t}",
                   f"Outputs/file_base={base}", "--color", "off"]
        with (output / f"point_{index}.log").open("w") as log:
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=log,
                                    stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"MOOSE failed: inspect results/point_{index}.log")
        with (ROOT / f"{base}_values_0000.csv").open() as handle:
            values = list(csv.DictReader(handle))
        if len(values) != 1:
            raise SystemExit("Expected one sampled element")
        moose = {key: float(value) for key, value in values[0].items()}
        direct = evaluate(c, t)
        for prop, unit in zip(PROPERTIES, UNITS):
            error = abs(moose[prop]-direct[prop])
            relative = error/abs(direct[prop]) if direct[prop] else error
            comparison.append(dict(point=index, c_gamma=c, T_K=t, property=prop,
                                   unit=unit, direct=direct[prop], moose=moose[prop],
                                   relative_error=relative,
                                   passed=math.isclose(moose[prop], direct[prop],
                                                       rel_tol=1e-10, abs_tol=0)))
        diffusion.append(dict(
            c_gamma=c, T_K=t,
            D_U_star_m2_s=moose["D_U_star_gamma"],
            D_Zr_star_m2_s=moose["D_Zr_star_gamma"],
            D_kinetic_m2_s=c*moose["D_U_star_gamma"]+(1-c)*moose["D_Zr_star_gamma"],
            beta_U_m2_mol_J_s=moose["beta_U_gamma"],
            beta_Zr_m2_mol_J_s=moose["beta_Zr_gamma"],
            M_c_m5_J_s=moose["M_c_gamma"],
        ))
        if 0 < c < 1:
            signs.append(dict(c_gamma=c, T_K=t, M_c_gamma=moose["M_c_gamma"],
                              M_T_gamma=moose["M_T_gamma"],
                              passed=moose["M_c_gamma"] > 0 and moose["M_T_gamma"] > 0))
        elif c == 0:
            pure_u = moose
        passed = sum(row["passed"] for row in comparison if row["point"] == index)
        print(f"c_gamma={c}, T={t} K: {passed}/{len(PROPERTIES)} material checks passed", flush=True)
    write_csv(output / "material_comparison.csv", comparison)
    write_csv(output / "sign_checks.csv", signs)
    write_csv(output / "diffusion_coefficients.csv", diffusion)
    with (ROOT / "reference" / "li_fig2_1100K.csv").open() as handle:
        references = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    paper = []
    for reference in references:
        species = reference["species"]
        if float(reference["T_K"]) != 1100 or float(reference["c_gamma"]) != 0:
            raise SystemExit("The stored paper reference does not match the pure-U check")
        calculated = pure_u[f"D_{species}_star_gamma"]
        difference = abs(math.log10(calculated)-float(reference["log10_D_paper"]))
        paper.append(dict(species=species, figure=reference["figure"], T_K=1100,
                          paper_D_m2_s=float(reference["D_paper_m2_s"]),
                          moose_D_m2_s=calculated, error_decade=difference,
                          tolerance_decade=0.1,
                          reading_uncertainty_decade=float(reference["reading_uncertainty_decade"]),
                          passed=difference <= 0.1))
        print(f"Li Fig. {reference['figure']}: {species}, error {difference:.4g} decade, "
              f"{'PASS' if difference <= 0.1 else 'FAIL'}", flush=True)
    write_csv(output / "paper_comparison.csv", paper)
    print(f"Material checks: {sum(row['passed'] for row in comparison)}/{len(comparison)}")
    print("Diffusion data: results/diffusion_coefficients.csv (D_kinetic is not the full interdiffusivity)")
    print(f"Chemical positivity / thermal preview: {sum(row['passed'] for row in signs)}/{len(signs)} mixed states")
    print(f"Maximum material relative error: {max(row['relative_error'] for row in comparison):.3e}")
    if not all(row["passed"] for row in comparison+signs+paper):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
