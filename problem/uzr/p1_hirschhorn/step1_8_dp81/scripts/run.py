"""Prepare and execute Step1_8; extraction, analysis and plotting are separate."""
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


def run_case(output='results',nx=1000,dtmax=100000,gamma_thermal_multiplier=9.981):
    from thermodynamics import prepare
    prepare(nx=nx,output=output)
    directory=ROOT/output
    (directory/'case.json').write_text(json.dumps(dict(nx=nx,initial_dt_s=10*1000/nx,
        dtmax_s=dtmax,end_time_s=24537600,thermal_scale=1,modifiers=dict(s_D_beta=2.722,s_gamma=9.981,s_Q_beta=.617,s_Q_gamma=1.395,gamma_thermal_multiplier=gamma_thermal_multiplier)),indent=2)+'\n')
    cmd=[str(ROOT.parents[3]/'palm-opt'),'-i','step1_8.i',f'Mesh/nx={nx}',
         f'initial_file={output}/initial_conditions.csv',f'gamma_thermal_multiplier_value={gamma_thermal_multiplier}',f'Executioner/dtmax={dtmax}',
         f'Executioner/TimeStepper/dt={10*1000/nx}',
         f'Outputs/file_base={output}/optimized','--color','off']
    print(f'Running {output}: {nx} elements, maximum dt {dtmax} s',flush=True)
    execute(cmd,directory,'optimized',24537600)


def jacobian_check():
    from thermodynamics import prepare
    prepare(nx=20,output='results/jacobian')
    command=[str(ROOT.parents[3]/'palm-opt'),'-i','step1_8.i','Mesh/nx=20',
             'initial_file=results/jacobian/initial_conditions.csv','Executioner/end_time=10',
             'Outputs/file_base=results/jacobian/check','-snes_test_jacobian','-mat_fd_type','ds','--color','off']
    execute(command,ROOT/'results/jacobian','check',10)
    print('PETSc finite-difference Jacobian comparison saved in results/jacobian/check.log')


def material_checks():
    states=[[900.15,.01,.42,.4],[930,.015,.4,.4],[935.15,.02,.3,.55],
            [975,.02,.22,1],[1014,.01,.08,1],[1100,.1,.2,.8]]
    modes=dict(shared={},chemical_only={'gamma_thermal_multiplier':1},
               unit=dict(s_D_beta=1,s_gamma=1,s_Q_beta=1,s_Q_gamma=1,gamma_thermal_multiplier=1))
    directory=ROOT/'results/material_checks';directory.mkdir(exist_ok=True)
    (directory/'states.json').write_text(json.dumps(dict(states=states,modes=modes),indent=2)+'\n')
    for mode,modifiers in modes.items():
        for i,(temp,ca,cg,phi) in enumerate(states):
            name=f'{mode}_{i}'
            cmd=[str(ROOT.parents[3]/'palm-opt'),'-i','inputs/material_check.i',
                f'T_value={temp}',f'ca_value={ca}',f'cg_value={cg}',f'phi_value={phi}',
                f'Outputs/file_base=results/material_checks/{name}','--color','off']
            cmd+=[f'{key}_value={value}' for key,value in modifiers.items()]
            execute(cmd,directory,name,0)
    print('Material probes complete; analyze separately with --materials-only.')


def unit_control():
    from thermodynamics import prepare
    prepare(nx=20,output='results/unit_control')
    cmd=[str(ROOT.parents[3]/'palm-opt'),'-i','step1_8.i','Mesh/nx=20',
         'initial_file=results/unit_control/initial_conditions.csv','Executioner/end_time=10',
         's_D_beta_value=1','s_gamma_value=1','s_Q_beta_value=1','s_Q_gamma_value=1',
         'Outputs/file_base=results/unit_control/check','--color','off']
    execute(cmd,ROOT/'results/unit_control','check',10)
    print('Unit-modifier control complete; analyze separately with --unit-control-only.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine',action='store_true',help='Also run 2000 elements and halved time limits')
    parser.add_argument('--jacobian-only',action='store_true',help='Only run a small-mesh PETSc Jacobian comparison')
    parser.add_argument('--literal-only',action='store_true',help='Only run the printed chemical-only gamma modifier interpretation')
    parser.add_argument('--materials-only',action='store_true')
    parser.add_argument('--unit-control-only',action='store_true')
    args=parser.parse_args()
    if Path(os.environ.get('CONDA_PREFIX','')).name!='moose':
        raise SystemExit('Run in the conda moose environment.')
    if args.materials_only:
        material_checks()
        return
    if args.unit_control_only:
        unit_control()
        return
    if args.jacobian_only:
        jacobian_check()
        return
    if args.literal_only:
        run_case('results/chemical_only',gamma_thermal_multiplier=1)
        return
    run_case()
    if args.refine:
        run_case('results/refinement',2000,50000)
    print('Execution complete; run scripts/analyze.py and scripts/plot.py separately.')


if __name__=='__main__':
    main()
