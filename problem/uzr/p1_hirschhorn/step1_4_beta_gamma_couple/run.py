"""Run the fitted-mobility couple and the Fig. 7 Li-gamma comparison."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analyze-only", action="store_true", help="Reuse completed PALM runs")
    args = parser.parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Use conda run --no-capture-output -n moose python -B run.py")
    os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
    os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))
    if not args.analyze_only:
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
    from analyze import main as analyze
    if not analyze():
        raise SystemExit("Simulation completed, but validation has unmet criteria; see results/summary.json")


if __name__ == "__main__":
    main()
