"""Run the DP-11 Baseline and controls. Preparation and execution only, including solver records."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
import re
import subprocess
import time

from heat import (B_END, CASES, EXTRAS, MESHES, PRINCIPAL, ROOT, controls, digest, directory,
                  initial_c, read, runs, target, times, write_json)
from thermodynamics import prepare


def accepted(log):
    """Every failed attempt must be followed by a retry of the same step."""
    attempts = re.split(r"^Time Step (\d+),", log, flags=re.M)
    expected = 1
    retries = 0
    for number, block in zip(attempts[1::2], attempts[2::2]):
        if int(number) == 0:
            continue
        if int(number) != expected:
            raise ValueError("Missing step or unmatched retry in PALM log")
        if "Solve failed, cutting timestep." in block:
            retries += 1
        elif "Solve Converged!" in block and "Solve Did NOT Converge!" not in block:
            expected += 1
        else:
            raise ValueError("Unresolved PALM solve attempt")
    if "Solve failed, cutting timestep." in attempts[-1]:
        raise ValueError("Last failed step has no successful retry")
    return expected-1, retries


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
    if (proc.returncode
            or not history.exists() or history.stat().st_mtime_ns < start):
        raise RuntimeError(f"Solver failure in {log}\n{log.read_text()[:600]}\n{log.read_text()[-1500:]}")
    h = read(history)
    if name == "dp11" and accepted(log.read_text())[0] != len(h)-1:
        raise RuntimeError(f"Unmatched accepted times in {log}")
    last = out/f"{name}_profile_{len(h)-1:04d}.csv"
    if abs(h["time"][-1]-end) > 1e-6 or not last.exists() or last.stat().st_mtime_ns < start:
        raise RuntimeError(f"Incomplete run at {history}")
    return dict(elapsed_s=(time.time_ns()-start)/1e9, history_sha256=digest(history),
                final_name=last.name, final_sha256=digest(last), completed=True)


def run_case(case, mesh, checks_only):
    nx, dt, cap = controls(case, mesh)
    schedule = times(case)
    out = directory(case, mesh)
    sub = out/"heat_checks"
    options = [f"Mesh/nx={nx}", f"sodium_target={target(case)}"]
    fresh = execute(sub, "fresh", ["-i", "inputs/heat_check.i", *options,
                                  f"AuxVariables/c/initial_condition={initial_c(case)}"], 1.)
    write_json(sub/"execution.json", fresh)
    if checks_only:
        return
    prepare(case, mesh)
    write_json(out/"case.json", dict(case=case, mesh=mesh, nx=nx, initial_dt_s=dt,
        dtmax_s=cap, end_time_s=schedule[-1], final_burnup=B_END, checkpoints_s=schedule,
        c0=initial_c(case),
        phase_porosity=True, fixed_porosity=None, sodium=target(case)))
    write_json(out/"execution.json", dict(completed=False))
    record = execute(out, "dp11", ["-i", "step2_5.i", *options,
        f"initial_file={out.relative_to(ROOT)}/initial_conditions.csv",
        f"Executioner/TimeStepper/dt={dt}", f"Executioner/dtmax={cap}",
        f"end_time_value={schedule[-1]}",
        "Outputs/csv/sync_times="+" ".join(str(t) for t in schedule[1:])], schedule[-1])
    files = [ROOT/"step2_5.i", *sorted((ROOT/"inputs").glob("*.i")),
             out/"case.json", out/"initial_conditions.csv", out/"dp11_command.json",
             sub/"fresh_command.json", sub/"fresh_profile_0001.csv"]
    record["input_sha256"] = {str(p.relative_to(ROOT)): digest(p) for p in files}
    record["application_sha256"] = digest(ROOT.parents[3]/"palm-opt")
    write_json(out/"execution.json", record)
    print(f"Finished {case} {mesh} in {record['elapsed_s']:.2f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=(*CASES, "all", "principal", "sensitivity"), default="all")
    parser.add_argument("--mesh", choices=(*MESHES, "both"), default="both")
    parser.add_argument("--jobs", type=int, default=1, help="Independent serial PALM processes")
    parser.add_argument("--checks-only", action="store_true", help="Only solve fresh heat")
    args = parser.parse_args()
    cases = {"principal": PRINCIPAL, "sensitivity": EXTRAS, "all": PRINCIPAL+EXTRAS}.get(
        args.case, (args.case,))
    meshes = MESHES if args.mesh == "both" else (args.mesh,)
    selected = runs(cases, meshes)
    if not selected or args.jobs < 1:
        parser.error("Select a valid case and mesh with at least one job")
    # Start the larger solves early when running several serial jobs.
    selected.sort(key=lambda item: controls(*item)[0]*times(item[0])[-1]/controls(*item)[2],
                  reverse=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(run_case, c, m, args.checks_only) for c, m in selected]
        for run in tasks:
            run.result()
