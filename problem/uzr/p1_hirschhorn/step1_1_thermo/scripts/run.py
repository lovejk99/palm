"""Run the PALM material probes and save their raw output and logs."""

import argparse
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
POINTS = ((0.02, 900.0), (0.22, 950.0), (0.67, 1023.15))
UNARY_POINTS = ((0.22, 298.15), (0.22, 1223.0), (0.22, 2127.999)) + tuple(
    (0.22, breakpoint+offset)
    for breakpoint in (941.5, 955.0, 1049.0) for offset in (-0.001, 0.0, 0.001))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-unaries", action="store_true",
                        help="run the additional unary verification points in results/reverification/")
    args = parser.parse_args()
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Run with: conda run --no-capture-output -n moose python -B scripts/run.py")
    output = ROOT / "results" / ("reverification" if args.verify_unaries else "")
    output.mkdir(parents=True, exist_ok=True)
    executable = ROOT.parents[3] / "palm-opt"
    points = POINTS + UNARY_POINTS if args.verify_unaries else POINTS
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


if __name__ == "__main__":
    main()
