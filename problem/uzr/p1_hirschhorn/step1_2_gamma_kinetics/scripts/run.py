"""Run the PALM material probes and save their raw output and logs."""

import argparse
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
# Keep the original point numbers; add the Zr endpoint and Step 1.3 alloy end.
POINTS = ((0.22, 1100.0), (0.44, 974.0), (0.0, 1100.0),
          (1.0, 1100.0), (0.13, 1223.0))


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Run with: conda run --no-capture-output -n moose python -B scripts/run.py")
    output = ROOT / "results"
    output.mkdir(exist_ok=True)
    executable = ROOT.parents[3] / "palm-opt"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    for index, (c, t) in enumerate(POINTS, 1):
        base = f"results/point_{index}"
        command = [str(executable), "-i", "step1_2.i", f"c_gamma_value={c}", f"T_value={t}",
                   f"Outputs/file_base={base}", "--color", "off"]
        with (output / f"point_{index}.log").open("w") as log:
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=log,
                                    stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"MOOSE failed: inspect results/point_{index}.log")


if __name__ == "__main__":
    main()
