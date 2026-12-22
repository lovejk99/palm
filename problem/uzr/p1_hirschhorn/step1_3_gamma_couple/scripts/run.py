"""Run the gamma diffusion couple and save the raw PALM output."""

import argparse
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-resolution", action="store_true",
                        help="Also halve the mesh spacing and maximum time step")
    args = parser.parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Use conda run --no-capture-output -n moose python -B scripts/run.py")
    (ROOT / "results").mkdir(exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    executable = ROOT.parents[3] / "palm-opt"
    with (ROOT / "results/run.log").open("w") as log:
        result = subprocess.run([str(executable), "-i", "step1_3.i", "--color", "off"],
                                cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise SystemExit("PALM failed; inspect results/run.log")
    if args.check_resolution:
        with (ROOT / "results/refined.log").open("w") as log:
            result = subprocess.run([str(executable), "-i", "step1_3.i", "Mesh/nx=2000",
                                     "Executioner/dtmax=900", "Outputs/file_base=results/refined",
                                     "--color", "off"], cwd=ROOT, env=env, stdout=log,
                                    stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit("Refinement failed; inspect results/refined.log")


if __name__ == "__main__":
    main()
