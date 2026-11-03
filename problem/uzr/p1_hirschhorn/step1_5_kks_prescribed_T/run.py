"""Run Step 1.5 for 284 EFPD and report implementation and paper checks separately."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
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
    parser.add_argument('--analyze-only', action='store_true', help='Use completed runs')
    parser.add_argument('--refine', action='store_true', help='Also check 2000 elements and dtmax=50000 s')
    args = parser.parse_args()
    if Path(os.environ.get('CONDA_PREFIX','')).name != 'moose':
        raise SystemExit('Run with conda run --no-capture-output -n moose python -B run.py')
    if not all((ROOT/'reference'/name).exists() for name in
               ['temperature.csv', 'temperature_smoothing.json', 'phase_targets.csv']):
        from digitize import main as digitize
        digitize()
    from analyze import main as analyze
    if not args.analyze_only:
        run_case('results',1000,100000)
    baseline = analyze()
    model_checks_passed = baseline['model_checks_passed']
    if args.refine:
        if not args.analyze_only:
            run_case('results/refinement',2000,50000)
        refined = analyze(output='results/refinement')
        model_checks_passed = model_checks_passed and refined['model_checks_passed']
        comparisons = {}
        for key in ['gamma_edge_um','alpha_beta_edge_um','center_c','surface_c',
                    'lever_rule_max_phi_error']:
            comparisons[key] = dict(baseline=baseline[key],refined=refined[key],
                                    difference=refined[key]-baseline[key])
        import numpy as np
        coarse = np.genfromtxt(ROOT/'results/final_profile.csv',delimiter=',',names=True)
        fine = np.genfromtxt(ROOT/'results/refinement/final_profile.csv',delimiter=',',names=True)
        for field in ['c', 'phi']:
            error = coarse[field]-np.interp(coarse['r_um'],fine['r_um'],fine[field])
            comparisons[field+'_profile'] = dict(maximum_difference=float(np.max(np.abs(error))),
                                                 rms_difference=float(np.sqrt(np.mean(error**2))))
        (ROOT/'results/refinement_comparison.json').write_text(json.dumps(comparisons,indent=2)+'\n')
        print('Targeted mesh/time-step comparison:', json.dumps(comparisons,indent=2))
    if not model_checks_passed:
        raise SystemExit('Reduced-model checks failed; see results/summary.json')
    if not baseline['paper_comparisons_passed']:
        print('Reduced-model checks passed; some full-model Fig. 3 targets were not met.',flush=True)
        raise SystemExit(1)
    print('All reduced-model checks and planned Fig. 3 comparisons passed.',flush=True)


if __name__=='__main__':
    main()
