"""Run frozen heat checks or a coupled DP-81 case. No extraction, analysis or plots."""
import argparse
import os
import subprocess
import time

from heat import (B_END, CASES, PROBES, REVIEW, ROOT, SENSITIVITIES, TS, checkpoints,
                  chemical_divisor, controls, digest, directory, initial_c, read, write_json)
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
        raise RuntimeError(f"Solver failure in {log}\n{log.read_text()[-1200:]}")
    h = read(history)
    last = out/f"{name}_profile_{len(h)-1:04d}.csv"
    if abs(h["time"][-1]-end) > 1e-6 or not last.exists() or last.stat().st_mtime_ns < start:
        raise RuntimeError(f"Incomplete run at {history}")
    return dict(elapsed_s=(time.time_ns()-start)/1e9, history_sha256=digest(history),
                final_name=last.name, final_sha256=digest(last), completed=True)


def heat_checks(case):
    sub = directory(case)/"heat_checks"
    for name, b in (("fresh", 0.), ("end", B_END)):
        execute(sub, name, ["-i", "inputs/heat_check.i", f"Mesh/nx={controls(case)[0]}",
                            f"AuxVariables/c/initial_condition={initial_c(case)}", f"B_value={b}"], 1.)


def material_probes():
    """Average the compiled k and qdot properties in a uniform one-element mesh."""
    deck = "inputs/material_check.i"
    for label, (c, t) in PROBES.items():
        sub = REVIEW/"materials"/label
        record = execute(sub, "probe", ["-i", deck, f"c_value={c}", f"delta_T={t-TS}",
                                      f"B_value={B_END}"], 0.)
        paths = [ROOT/deck, ROOT/"inputs/heat_parameters.i", ROOT/"inputs/heat_materials.i",
                 sub/"probe_command.json"]
        record["input_sha256"] = {str(p.relative_to(ROOT)): digest(p) for p in paths}
        write_json(sub/"execution.json", record)


def overrides(case):
    """Generate only the requested input differences from the unchanged production deck."""
    args = []
    if case == "half_time":
        times = checkpoints(case)
        args.extend([f"end_time_value={times[-1]}",
                     "Outputs/csv/sync_times="+" ".join(str(v) for v in times[1:])])
    if chemical_divisor(case) == 1:
        text = (ROOT/"inputs/kinetics.i").read_text()
        expr = text.split("[chemical_mobility]", 1)[1].split("[]", 1)[0]
        expr = expr.split("expression = '", 1)[1].split("'", 1)[0]
        if not expr.endswith(")/5"):
            raise ValueError("Expected the inherited chemical mobility divided by five")
        args.append("Materials/chemical_mobility/expression="+expr.removesuffix("/5"))
    return args


def run_case(case):
    nx, dt, cap = controls(case)
    times = checkpoints(case)
    out = directory(case)
    prepare(case)
    write_json(out/"case.json", dict(case=case, nx=nx, initial_dt_s=dt, dtmax_s=cap,
        end_time_s=times[-1], final_burnup=B_END, checkpoints_s=times, porosity=0, sodium=0,
        c0=initial_c(case), chemical_divisor=chemical_divisor(case)))
    write_json(out/"execution.json", dict(completed=False))
    record = execute(out, "dense", ["-i", "step2_2.i", f"Mesh/nx={nx}",
        f"initial_file={out.relative_to(ROOT)}/initial_conditions.csv",
        f"Executioner/TimeStepper/dt={dt}", f"Executioner/dtmax={cap}", *overrides(case)], times[-1])
    files = [ROOT/"step2_2.i", *sorted((ROOT/"inputs").glob("*.i")),
             out/"case.json", out/"initial_conditions.csv"]
    files.append(out/"dense_command.json")
    record["input_sha256"] = {str(p.relative_to(ROOT)): digest(p) for p in files if p.name != "material_check.i"}
    record["application_sha256"] = digest(ROOT.parents[3]/"palm-opt")
    write_json(out/"execution.json", record)
    print(f"Finished {case} in {record['elapsed_s']:.2f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=(*CASES, *SENSITIVITIES, "both", "review", "materials"), default="both")
    parser.add_argument("--checks-only", action="store_true", help="Only solve fixed-composition heat")
    args = parser.parse_args()
    if args.case == "materials" and args.checks_only:
        parser.error("--case materials only evaluates properties")
    if args.case in ("review", "materials") and not args.checks_only:
        material_probes()
    cases = {"both": CASES, "review": SENSITIVITIES, "materials": ()}
    for key in cases.get(args.case, (args.case,)):
        heat_checks(key)
        if not args.checks_only:
            run_case(key)
