"""Report Step 1.5 fields, numerical diagnostics, and differences from Fig. 3."""
import argparse
import csv
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / '.cache'))
import numpy as np
from thermodynamics import R, VM, RADIUS, END_TIME, C0, energy, equilibrium, switch, alpha_beta_switch


def read(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))


def crossing(x, values, target):
    found = np.flatnonzero((values[:-1]-target)*(values[1:]-target) <= 0)
    if len(found) != 1:
        raise RuntimeError(f'Expected one crossing of {target}, found {len(found)}')
    i = found[0]
    return float(x[i]+(target-values[i])/(values[i+1]-values[i])*(x[i+1]-x[i]))


def kks_checks(data):
    """Reassemble weak KKS constraints, using two-point quadrature and 2*pi*r."""
    x = data['x']
    dx = np.diff(x)
    residuals = np.zeros((3, len(x)))
    volume = np.zeros(len(x))
    mass = 0.0
    for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
        left, right = (1-xi)/2, (1+xi)/2
        values = {key: left*data[key][:-1]+right*data[key][1:]
                  for key in ['c','phi','c_alpha_beta','c_gamma','w','T']}
        r = left*x[:-1]+right*x[1:]
        weight = dx/2*2*np.pi*r
        h = switch(values['phi'])
        fa = energy('alpha_beta',values['c_alpha_beta'],values['T'])
        fg = energy('gamma',values['c_gamma'],values['T'])
        errors = np.array([(1-h)*values['c_alpha_beta']+h*values['c_gamma']-values['c'],
                           fa[1]-fg[1], fa[1]-values['w']])
        residuals[:,:-1] += errors*left*weight
        residuals[:,1:] += errors*right*weight
        volume[:-1] += left*weight
        volume[1:] += right*weight
        mass += np.dot(weight, values['c'])
    residuals /= volume
    residuals[1:] /= R*data['T']/VM
    maxima = np.max(np.abs(residuals), axis=1)
    h = switch(data['phi'])
    nodal_balance = (1-h)*data['c_alpha_beta']+h*data['c_gamma']-data['c']
    nodal_pot = (energy('alpha_beta',data['c_alpha_beta'],data['T'])[1]
                 -energy('gamma',data['c_gamma'],data['T'])[1])*VM
    return dict(weak_partition_residual=float(maxima[0]),
                weak_equal_potential_residual=float(maxima[1]),
                weak_potential_definition_residual=float(maxima[2]),
                nodal_partition_discrepancy=float(np.max(np.abs(nodal_balance))),
                nodal_potential_discrepancy_J_mol=float(np.max(np.abs(nodal_pot))),
                reconstructed_RZ_mass=float(mass))


def main(output='results', label='prescribed_T'):
    directory = ROOT / output
    history = read(directory / f'{label}.csv')
    end = float(history['time'][-1])
    if not np.isclose(end, END_TIME, rtol=0, atol=1e-6):
        raise RuntimeError(f'Incomplete run: reached {end} s, require {END_TIME} s')
    # FINAL vector output uses the number of history rows (including INITIAL).
    # File modification times can select an unrelated, older run after copying.
    profile = directory / f'{label}_profile_{len(history):04d}.csv'
    if not profile.exists():
        raise RuntimeError(f'Missing final profile for the completed run: {profile}')
    data = read(profile)
    r, t, c, phi = data['x']*1e6, data['T'], data['c'], data['phi']
    initial = read(directory / 'initial_conditions.csv')
    if len(data) != len(initial) or not np.allclose(data['x'], initial['r_m'], rtol=0, atol=1e-14):
        raise RuntimeError('Final profile and initialization use different meshes')
    hab = alpha_beta_switch(t)
    alpha, beta = (1-hab)*(1-phi), hab*(1-phi)
    gamma_edge = crossing(r, phi, .75)
    ab_edge = crossing(r, hab, .5)
    values = {'gamma_edge_phi_0.75':gamma_edge, 'alpha_beta_equal':ab_edge,
              'phi_at_1250_um':float(np.interp(1250,r,phi)),
              'phi_at_1900_um':float(np.interp(1900,r,phi))}
    targets = []
    with (ROOT / 'reference/phase_targets.csv').open() as f:
        for row in csv.DictReader(f):
            paper = float(row['paper'])
            value = values[row['quantity']]
            targets.append(dict(quantity=row['quantity'],paper=paper,calculated=value,
                                signed_error=value-paper,absolute_error=abs(value-paper),unit=row['unit']))
    with (directory / 'paper_comparison.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(targets[0]))
        writer.writeheader(); writer.writerows(targets)
    ca, cg, h_eq, phi_eq = equilibrium(c,t)
    # Predeclared exclusion: half the 500-um diffuse-interface parameter around
    # the gamma edge, and 50 um around the alpha/beta switch (a 2-K smoothing).
    away = (np.abs(r-gamma_edge)>250)&(np.abs(r-ab_edge)>50)
    lever_error = float(np.max(np.abs(phi[away]-phi_eq[away])))
    mass_error=float(np.max(np.abs(history['mass']/history['mass'][0]-1)))
    expected_mass=C0*np.pi*RADIUS**2
    mass_initial_error=abs(float(history['mass'][0])/expected_mass-1)
    overshoot=max(0,float(history['phi_max'].max()-1),float(-history['phi_min'].min()))
    kks=kks_checks(data)
    fixed_T_error=float(np.max(np.abs(t-initial['T'])))
    report=dict(end_time_s=end,end_time_EFPD=end/86400,nx=len(data)-1,
                final_profile_file=profile.name,
                mass_error=mass_error,initial_RZ_mass_relative_error=mass_initial_error,
                maximum_phi_overshoot=overshoot,
                c_min_history=float(history['c_min'].min()),c_max_history=float(history['c_max'].max()),
                phi_min_history=float(history['phi_min'].min()),phi_max_history=float(history['phi_max'].max()),fixed_temperature_error_K=fixed_T_error,
                c_min_final=float(c.min()),c_max_final=float(c.max()),center_c=float(c[0]),
                surface_c=float(c[-1]),gamma_edge_um=gamma_edge,alpha_beta_edge_um=ab_edge,
                lever_rule_max_phi_error=lever_error,
                lever_rule_nodes_checked=int(away.sum()),kks=kks,
                paper_comparisons=targets,
                interpretation='Fig. 3 includes thermotransport and evolving T; this run has fixed T and M_T=0.')
    (directory/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savetxt(directory/'final_profile.csv',np.column_stack((r,t,c,phi,alpha,beta,phi_eq,
               data['c_alpha_beta'],data['c_gamma'],data['w'])),delimiter=',',
               header='r_um,T_K,c,phi,eta_alpha,eta_beta,phi_equilibrium,c_alpha_beta,c_gamma,w',comments='')
    print(json.dumps(report,indent=2),flush=True)
    return report


def compare_refinement(baseline, refined):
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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine', action='store_true', help='Analyze and compare the completed refinement')
    args = parser.parse_args()
    baseline = main()
    if args.refine:
        refined = main(output='results/refinement')
        compare_refinement(baseline, refined)

