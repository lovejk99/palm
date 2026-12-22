"""Initialize and execute the two Step 1.4 mobility cases; do not analyze or plot."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Use conda run --no-capture-output -n moose python -B scripts/run.py")
    from thermodynamics import prepare
    prepare()
    executable = ROOT.parents[3] / "palm-opt"
    for label, use_li in (("beta_gamma", 0), ("dictra_gamma", 1)):
        log_path = ROOT / "results" / f"{label}.log"
        command = [str(executable), "-i", "step1_4.i", f"use_li_gamma={use_li}",
                   f"Outputs/file_base=results/{label}", "--color", "off"]
        print(f"Running {label} to 59400 s; log: {log_path.relative_to(ROOT)}", flush=True)
        with log_path.open("w") as log:
            result = subprocess.run(command, cwd=ROOT,
                                    env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
                                    stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"PALM failed; inspect {log_path}")
    print("Simulations complete. Run scripts/analyze.py and scripts/plot.py in the analysis environment.")


if __name__ == "__main__":
    main()
