"""Prepare initial fields and execute Step1_6 cases or uniform material probes."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
PROBE_STATES = [(900.15,.015,.40,0), (934.15,.02,.30,.45),
                (935.15,.02,.30,.45), (936.15,.02,.30,.45),
                (955,.01,.25,.80), (979.5002186806572,.01,.22,1)]


def execute(command, directory, name):
    directory.mkdir(parents=True, exist_ok=True)
    (directory/f'{name}_command.json').write_text(json.dumps(command,indent=2)+'\n')
    with (directory/f'{name}.log').open('w') as log:
        subprocess.run(command,cwd=ROOT,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),
                       stdout=log,stderr=subprocess.STDOUT,check=True)


def run_case(output, nx=1000, dtmax=100000, thermal_scale=1):
    from thermodynamics import prepare
    prepare(nx=nx,output=output)
    command=[str(ROOT.parents[3]/'palm-opt'),'-i','step1_6.i',f'Mesh/nx={nx}',
             f'initial_file={output}/initial_conditions.csv',f'Executioner/dtmax={dtmax}',
             f'Executioner/TimeStepper/dt={10*1000/nx}',f'thermal_scale={thermal_scale}',
             f'Outputs/file_base={output}/thermotransport','--color','off']
    print(f'Running {output}: nx={nx}, thermal_scale={thermal_scale}',flush=True)
    directory=ROOT/output
    (directory/'case.json').write_text(json.dumps(dict(nx=nx,dtmax_s=dtmax,
        initial_dt_s=10*1000/nx,thermal_scale=thermal_scale,end_time_s=24537600),indent=2)+'\n')
    execute(command,directory,'thermotransport')


def material_checks():
    directory=ROOT/'results/material_checks'
    directory.mkdir(parents=True,exist_ok=True)
    (directory/'states.json').write_text(json.dumps(PROBE_STATES,indent=2)+'\n')
    for i,(t,ca,cg,phi) in enumerate(PROBE_STATES):
        name=f'point_{i}'
        command=[str(ROOT.parents[3]/'palm-opt'),'-i','inputs/material_check.i',
                 f'T_value={t}',f'ca_value={ca}',f'cg_value={cg}',f'phi_value={phi}',
                 f'Outputs/file_base=results/material_checks/{name}','--color','off']
        execute(command,directory,name)
    print('Uniform material probes complete.',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zero-thermal',action='store_true',help='Also run thermal_scale=0 control')
    parser.add_argument('--refine',action='store_true',help='Also run 2000 elements with halved time-step limits')
    parser.add_argument('--materials-only',action='store_true',help='Only execute uniform material probes')
    args=parser.parse_args()
    if Path(os.environ.get('CONDA_PREFIX','')).name!='moose':
        raise SystemExit('Use conda run --no-capture-output -n moose python -B scripts/run.py')
    if args.materials_only:
        material_checks()
        return
    run_case('results')
    if args.zero_thermal:
        run_case('results/zero_thermal',thermal_scale=0)
    if args.refine:
        run_case('results/refinement',nx=2000,dtmax=50000)
    print('Execution complete. Analyze with scripts/analyze.py; plot with scripts/plot.py.')


if __name__=='__main__':
    main()
