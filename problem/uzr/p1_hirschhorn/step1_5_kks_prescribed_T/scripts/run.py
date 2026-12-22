"""Initialize and execute Step 1.5; analysis and plotting are separate commands."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / '.cache'))


def run_case(output, nx, dtmax):
    from thermodynamics import prepare
    prepare(nx=nx, output=output)
    directory = ROOT/output
    executable = ROOT.parents[3]/'palm-opt'
    command = [str(executable), '-i', 'step1_5.i', f'Mesh/nx={nx}',
               f'initial_file={output}/initial_conditions.csv', f'Executioner/dtmax={dtmax}',
               f'Executioner/TimeStepper/dt={10*1000/nx}',
               f'Outputs/file_base={output}/prescribed_T', '--color', 'off']
    print(f'Running {nx} elements to 284 EFPD; log: {output}/prescribed_T.log', flush=True)
    (directory/'command.json').write_text(json.dumps(command,indent=2)+'\n')
    with (directory/'prescribed_T.log').open('w') as log:
        result = subprocess.run(command,cwd=ROOT,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),
                                stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        raise SystemExit(f'PALM failed; inspect {output}/prescribed_T.log')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine', action='store_true', help='Also check 2000 elements and dtmax=50000 s')
    args = parser.parse_args()
    if Path(os.environ.get('CONDA_PREFIX','')).name != 'moose':
        raise SystemExit('Run with conda run --no-capture-output -n moose python -B scripts/run.py')
    if not (ROOT/'reference/temperature_smoothing.json').exists():
        raise SystemExit('Missing prescribed temperature; run scripts/digitize.py first.')
    run_case('results',1000,100000)
    if args.refine:
        run_case('results/refinement',2000,50000)
    print('Simulations complete. Next: scripts/analyze.py, then scripts/plot.py.')


if __name__=='__main__':
    main()
