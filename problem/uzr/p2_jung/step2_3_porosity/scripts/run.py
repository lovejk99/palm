"""Run the DP-81 dry series. Preparation and execution only, including solver records."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
import subprocess
import time

from heat import (B_END, CASES, C0, END_TIME, MESHES, ROOT, TIMES, digest, directory,
                  read, write_json)
from thermodynamics import prepare


def execute(out, name, command, end):
    out.mkdir(parents=True, exist_ok=True)
    log = out/f"{name}.log"
    cmd = [str(ROOT.parents[3]/"palm-opt"), *command,
           f"Outputs/file_base={out.relative_to(ROOT)}/{name}", "--color", "off"]
    write_json(out/f"{name}_command.json", cmd)
    print(f"Running {out.relative_to(ROOT)}/{name}", flush=True)
    start = time.time_ns()
    with log.open("w") as stream:
        proc = subprocess.run(cmd, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
                              env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
    history = out/f"{name}.csv"
    if (proc.returncode or "Aborting as solve did not converge" in log.read_text()
            or not history.exists() or history.stat().st_mtime_ns < start):
        raise RuntimeError(f"Solver failure in {log}\n{log.read_text()[:600]}\n{log.read_text()[-1500:]}")
    h = read(history)
    last = out/f"{name}_profile_{len(h)-1:04d}.csv"
    if abs(h["time"][-1]-end) > 1e-6 or not last.exists() or last.stat().st_mtime_ns < start:
        raise RuntimeError(f"Incomplete run at {history}")
    return dict(elapsed_s=(time.time_ns()-start)/1e9, history_sha256=digest(history),
                final_name=last.name, final_sha256=digest(last), completed=True)


def run_case(case, mesh, checks_only):
    nx, dt, cap = MESHES[mesh]
    out = directory(case, mesh)
    sub = out/"heat_checks"
    phase = CASES[case] is None
    options = [f"Mesh/nx={nx}", f"phase_porosity={int(phase)}",
               f"fixed_porosity={CASES[case] or 0.}"]
    fresh = execute(sub, "fresh", ["-i", "inputs/heat_check.i", *options], 1.)
    write_json(sub/"execution.json", fresh)
    if checks_only:
        return
    prepare(case, mesh)
    write_json(out/"case.json", dict(case=case, mesh=mesh, nx=nx, initial_dt_s=dt,
        dtmax_s=cap, end_time_s=END_TIME, final_burnup=B_END, checkpoints_s=TIMES, c0=C0,
        phase_porosity=phase, fixed_porosity=CASES[case], sodium=0))
    write_json(out/"execution.json", dict(completed=False))
    record = execute(out, "porous", ["-i", "step2_3.i", *options,
        f"initial_file={out.relative_to(ROOT)}/initial_conditions.csv",
        f"Executioner/TimeStepper/dt={dt}", f"Executioner/dtmax={cap}"], END_TIME)
    files = [ROOT/"step2_3.i", *sorted((ROOT/"inputs").glob("*.i")),
             out/"case.json", out/"initial_conditions.csv", out/"porous_command.json",
             sub/"fresh_command.json", sub/"fresh_profile_0001.csv"]
    record["input_sha256"] = {str(p.relative_to(ROOT)): digest(p) for p in files}
    record["application_sha256"] = digest(ROOT.parents[3]/"palm-opt")
    write_json(out/"execution.json", record)
    print(f"Finished {case} {mesh} in {record['elapsed_s']:.2f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=(*CASES, "all"), default="all")
    parser.add_argument("--mesh", choices=(*MESHES, "both"), default="both")
    parser.add_argument("--jobs", type=int, default=1, help="Independent serial PALM processes")
    parser.add_argument("--checks-only", action="store_true", help="Only solve fresh heat")
    args = parser.parse_args()
    cases = CASES if args.case == "all" else (args.case,)
    meshes = MESHES if args.mesh == "both" else (args.mesh,)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = [pool.submit(run_case, c, m, args.checks_only) for m in meshes for c in cases]
        for run in runs:
            run.result()
