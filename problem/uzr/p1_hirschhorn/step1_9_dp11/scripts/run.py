"""Prepare and execute DP-11 or independent DP-81 studies; no analysis/plotting."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

sys.dont_write_bytecode = True
from config import ROOT, PINS, CASES, STUDIES, directory, sync_times


def require_final_time(path, expected):
    if not path.exists():
        raise RuntimeError(f'Solver history missing: {path}')
    with path.open() as f:
        rows = list(csv.DictReader(f))
    reached = float(rows[-1]['time']) if rows else float('nan')
    if not math.isclose(reached, expected, rel_tol=0, abs_tol=1e-6):
        raise RuntimeError(f'Incomplete solve: {reached} s, expected {expected} s')


def run_case(name, jacobian=False):
    from thermodynamics import prepare
    case = dict(CASES[name])
    pin = PINS[case['pin']]
    out = ROOT/'results/jacobian' if jacobian else directory(name)
    if jacobian:
        case['nx'] = 20
    out.mkdir(parents=True, exist_ok=True)
    # Never allow stale history to turn a failed rerun into apparent completion.
    for path in out.glob('optimized*.csv'):
        path.unlink()
    output = str(out.relative_to(ROOT))
    prepare(nx=case['nx'], output=output, pin=case['pin'])
    case.update(pin_conditions=pin, end_time_s=10. if jacobian else pin['end_time_s'])
    case['sync_times_s'] = sync_times(case['pin'])
    (out/'case.json').write_text(json.dumps(case, indent=2)+'\n')
    cmd = [str(ROOT.parents[3]/'palm-opt'), '-i', 'step1_9.i',
           f"Mesh/nx={case['nx']}", f'initial_file={output}/initial_conditions.csv',
           f"Ts_value={pin['surface_T_K']}", f"power_value={pin['power_W_m']}",
           f"B_end_value={pin['burnup_end']}", f"end_time_value={pin['end_time_s']}",
           f"Executioner/end_time={case['end_time_s']}",
           f"Executioner/dtmax={case['dtmax_s']}",
           f"Executioner/TimeStepper/dt={case['initial_dt_s']}",
           'Outputs/csv/sync_times='+' '.join(f'{v:.12g}' for v in case['sync_times_s']),
           f'Outputs/file_base={output}/optimized', '--color', 'off']
    if jacobian:
        cmd += ['-snes_test_jacobian', '-mat_fd_type', 'ds']
    (out/'command.json').write_text(json.dumps(cmd, indent=2)+'\n')
    print(f'Running {name}: {case}', flush=True)
    start = time.monotonic()
    with (out/'optimized.log').open('w') as log:
        subprocess.run(cmd, cwd=ROOT, env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    if 'Aborting as solve did not converge' in (out/'optimized.log').read_text():
        raise RuntimeError(f'Solver aborted: {out}/optimized.log')
    require_final_time(out/'optimized.csv', case['end_time_s'])
    files = [ROOT/'step1_9.i', *sorted((ROOT/'inputs').glob('*.i')),
             *sorted((ROOT/'scripts').glob('*.py'))]
    record = dict(elapsed_s=time.monotonic()-start,
                  application_sha256=hashlib.sha256((ROOT.parents[3]/'palm-opt').read_bytes()).hexdigest(),
                  input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (out/'execution.json').write_text(json.dumps(record, indent=2)+'\n')
    print(f'Completed {name}: {record["elapsed_s"]:.1f} s wall time', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--case', choices=CASES, default='dp11')
    modes.add_argument('--studies', action='store_true', help='Run four DP-81 mesh/time cases sequentially')
    modes.add_argument('--jacobian-only', action='store_true')
    args = parser.parse_args()
    if Path(os.environ.get('CONDA_PREFIX', '')).name != 'moose':
        raise SystemExit('Use the conda moose environment.')
    for name in STUDIES if args.studies else (args.case,):
        run_case(name, jacobian=args.jacobian_only)


if __name__ == '__main__':
    main()
