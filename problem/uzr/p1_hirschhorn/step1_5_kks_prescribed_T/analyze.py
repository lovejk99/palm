"""Check the reduced Step 1.5 model and compare with Hirschhorn's full Fig. 3."""
import csv
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / '.cache'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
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
                tolerance=1e-8, passed=bool(np.all(maxima<1e-8)),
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
            paper, tolerance = float(row['paper']),float(row['tolerance'])
            value = values[row['quantity']]
            targets.append(dict(quantity=row['quantity'],paper=paper,calculated=value,
                                absolute_error=abs(value-paper),tolerance=tolerance,
                                unit=row['unit'],passed=abs(value-paper)<=tolerance))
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
    bounds=bool(history['c_min'].min()>0 and history['c_max'].max()<1 and overshoot<=1e-6
                and np.all((data['c_alpha_beta']>0)&(data['c_alpha_beta']<1))
                and np.all((data['c_gamma']>0)&(data['c_gamma']<1)))
    kks=kks_checks(data)
    fixed_T_error=float(np.max(np.abs(t-initial['T'])))
    model_passed=bool(mass_error<1e-6 and mass_initial_error<1e-12 and lever_error<=.02
                      and bounds and kks['passed'] and fixed_T_error<1e-10)
    report=dict(end_time_s=end,end_time_EFPD=end/86400,nx=len(data)-1,
                final_profile_file=profile.name,
                mass_error=mass_error,initial_RZ_mass_relative_error=mass_initial_error,
                mass_tolerance=1e-6,maximum_phi_overshoot=overshoot,phi_overshoot_allowance=1e-6,
                bounds_passed=bounds,fixed_temperature_error_K=fixed_T_error,
                c_min_final=float(c.min()),c_max_final=float(c.max()),center_c=float(c[0]),
                surface_c=float(c[-1]),gamma_edge_um=gamma_edge,alpha_beta_edge_um=ab_edge,
                lever_rule_max_phi_error=lever_error,lever_rule_tolerance=.02,
                lever_rule_nodes_checked=int(away.sum()),kks=kks,
                model_checks_passed=model_passed,paper_comparisons=targets,
                paper_comparisons_passed=all(row['passed'] for row in targets),
                interpretation='Fig. 3 includes thermotransport and evolving T; this run has fixed T and M_T=0.')
    (directory/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savetxt(directory/'final_profile.csv',np.column_stack((r,t,c,phi,alpha,beta,phi_eq,
               data['c_alpha_beta'],data['c_gamma'],data['w'])),delimiter=',',
               header='r_um,T_K,c,phi,eta_alpha,eta_beta,phi_equilibrium,c_alpha_beta,c_gamma,w',comments='')
    # Comparison shows the observable actually plotted by Hirschhorn: phi,
    # not h(phi), although h enters the KKS mass partition.
    fig,axes=plt.subplots(2,2,figsize=(11,8),sharex=True)
    ax=axes[0,0]
    for name,color,value in [('alpha','tab:blue',alpha),('beta','tab:green',beta),('gamma','tab:purple',phi)]:
        source=read(ROOT/'reference'/f'fig3_{name}.csv')
        ax.plot(source['r_um'],source['fraction'],'--',color=color,alpha=.65)
        ax.plot(r,value,color=color,label=name)
    ax.set(ylabel='Phase field / fraction',ylim=(-.02,1.02),title='Solid: Step 1.5; dashed: full-model Fig. 3')
    ax.legend(ncol=3)
    temperature_pixels=read(ROOT/'reference/fig3_temperature_pixels.csv')
    axes[0,1].plot(temperature_pixels['r_um'],temperature_pixels['T_C'],'.',
                   color='0.6',ms=2,label='Fig. 3 pixels')
    axes[0,1].plot(r,t-273.15,color='tab:red',label='smooth reconstruction')
    axes[0,1].set(ylabel='Temperature (C)',title='Prescribed temperature, held fixed')
    axes[0,1].legend()
    axes[1,0].plot(r,initial['c'],'--',color='0.5',label='initial')
    axes[1,0].plot(r,c,color='black',label='284 EFPD, no thermotransport')
    axes[1,0].set(ylabel='Zr atom fraction',xlabel='Radius (um)')
    axes[1,0].legend()
    axes[1,1].plot(r,phi,label='evolved phi')
    axes[1,1].plot(r,phi_eq,'--',label='local lever-rule phi')
    axes[1,1].axvspan(gamma_edge-250,gamma_edge+250,color='0.9')
    axes[1,1].axvspan(ab_edge-50,ab_edge+50,color='0.9')
    axes[1,1].set(ylabel='Gamma order parameter',xlabel='Radius (um)',title='Shading: excluded from local-equilibrium check')
    axes[1,1].legend()
    for ax in axes.flat:
        ax.set_xlim(0,2170); ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(directory/'comparison.png',dpi=180)
    fig.savefig(directory/'comparison.pdf')
    plt.close(fig)
    print(json.dumps(report,indent=2),flush=True)
    return report


if __name__=='__main__':
    main()
