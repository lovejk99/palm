"""Run the gamma diffusion couple and its paper/conservation/Matano checks."""

import os
import argparse
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-resolution", action="store_true",
                        help="Also halve the mesh spacing and maximum time step")
    parser.add_argument('--exploratory', action='store_true',
                        help='Plot the chosen end_time against the 120-h paper reference')
    args = parser.parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Use conda run --no-capture-output -n moose python -B run.py")
    (ROOT / "results").mkdir(exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLCONFIGDIR=str(ROOT / ".mplconfig"),
               XDG_CACHE_HOME=str(ROOT / ".cache"))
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
    # The shipped digitization is fixed reference data; it is not regenerated
    # from model predictions. digitize.py can recreate it from the source SVG.
    from analyze import main as analyze
    passed = analyze(exploratory=args.exploratory)
    if not passed:
        print("Simulation finished; overall validation is not established. "
              "See numerical_checks_passed and paper_validation_status in results/summary.json.")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
