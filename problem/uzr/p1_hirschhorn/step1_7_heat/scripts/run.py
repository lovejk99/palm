"""Prepare and execute Step1_7; extraction, analysis and plotting are separate."""
import argparse
import csv
import math
import json
import os
from pathlib import Path
import subprocess
import sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]


def require_final_time(path,expected_end):
    """MOOSE can return zero after a failed steady solve; require saved completion."""
    if not path.exists():
        raise RuntimeError(f'Solver did not write its history: {path}')
    with path.open() as f:
        rows=list(csv.DictReader(f))
    reached=float(rows[-1]['time']) if rows else float('nan')
    if not math.isclose(reached,expected_end,rel_tol=0,abs_tol=1e-6):
        raise RuntimeError(f'Incomplete solver output: {reached} s; expected {expected_end} s')


def execute(command,directory,name,expected_end):
    directory.mkdir(parents=True,exist_ok=True)
    (directory/f'{name}_command.json').write_text(json.dumps(command,indent=2)+'\n')
    with (directory/f'{name}.log').open('w') as log:
        subprocess.run(command,cwd=ROOT,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    if 'Aborting as solve did not converge' in (directory/f'{name}.log').read_text():
        raise RuntimeError(f'Solver aborted; see {directory/name}.log')
    require_final_time(directory/f'{name}.csv',expected_end)


def run_case(output='results',nx=1000,dtmax=100000):
    from thermodynamics import prepare
    prepare(nx=nx,output=output)
    directory=ROOT/output
    (directory/'case.json').write_text(json.dumps(dict(nx=nx,initial_dt_s=10*1000/nx,
        dtmax_s=dtmax,end_time_s=24537600,thermal_scale=1),indent=2)+'\n')
    cmd=[str(ROOT.parents[3]/'palm-opt'),'-i','step1_7.i',f'Mesh/nx={nx}',
         f'initial_file={output}/initial_conditions.csv',f'Executioner/dtmax={dtmax}',
         f'Executioner/TimeStepper/dt={10*1000/nx}',
         f'Outputs/file_base={output}/coupled_heat','--color','off']
    print(f'Running {output}: {nx} elements, maximum dt {dtmax} s',flush=True)
    execute(cmd,directory,'coupled_heat',24537600)


def heat_checks():
    for index,burnup in enumerate([0,.0075,.015,.036]):
        name=f'frozen_{index}'
        cmd=[str(ROOT.parents[3]/'palm-opt'),'-i','inputs/heat_check.i',f'B_value={burnup}',
             f'Outputs/file_base=results/heat_checks/{name}','--color','off']
        execute(cmd,ROOT/'results/heat_checks',name,1)
    cmd=[str(ROOT.parents[3]/'palm-opt'),'-i','inputs/heat_check.i','constant_heat=1',
         'Outputs/file_base=results/heat_checks/constant','--color','off']
    execute(cmd,ROOT/'results/heat_checks','constant',1)
    print('Heat-only checks complete.',flush=True)


def jacobian_check():
    from thermodynamics import prepare
    prepare(nx=20,output='results/jacobian')
    command=[str(ROOT.parents[3]/'palm-opt'),'-i','step1_7.i','Mesh/nx=20',
             'initial_file=results/jacobian/initial_conditions.csv','Executioner/end_time=10',
             'Outputs/file_base=results/jacobian/check','-snes_test_jacobian','-mat_fd_type','ds','--color','off']
    execute(command,ROOT/'results/jacobian','check',10)
    print('PETSc finite-difference Jacobian comparison saved in results/jacobian/check.log')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine',action='store_true',help='Also run 2000 elements and halved time limits')
    parser.add_argument('--checks-only',action='store_true',help='Only run independent heat checks')
    parser.add_argument('--jacobian-only',action='store_true',help='Only run a small-mesh PETSc Jacobian comparison')
    args=parser.parse_args()
    if Path(os.environ.get('CONDA_PREFIX','')).name!='moose':
        raise SystemExit('Run in the conda moose environment.')
    if args.jacobian_only:
        jacobian_check()
        return
    if args.checks_only:
        heat_checks()
        return
    run_case()
    if args.refine:
        run_case('results/refinement',2000,50000)
    print('Execution complete; run scripts/analyze.py and scripts/plot.py separately.')


if __name__=='__main__':
    main()
