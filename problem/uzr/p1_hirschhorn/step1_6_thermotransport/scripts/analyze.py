"""Analyze completed Step1_6 cases and material probes; no simulation or plotting."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode=True
import numpy as np
from diagnostics import read,load_completed,crossing,kks_checks
from kinetics import evaluate,flux_table,FLUX_HEADER
from thermodynamics import RADIUS,C0,equilibrium,alpha_beta_switch
ROOT=Path(__file__).resolve().parents[1]


def write_rows(path,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def material_checks():
    directory=ROOT/'results/material_checks'
    states=json.loads((directory/'states.json').read_text())
    props=['beta_U_gamma','beta_Zr_gamma','M_li_gamma','M_c',
           'M_T_alpha','M_T_beta','M_T_gamma','M_T']
    rows=[]
    for i,(t,ca,cg,phi) in enumerate(states):
        actual=read(directory/f'point_{i}_values_0000.csv')[0]
        expected=evaluate(ca,cg,phi,t)
        for prop in props:
            a,b=float(actual[prop]),float(expected[prop])
            rows.append(dict(state=i,T_K=t,c_alpha_beta=ca,c_gamma=cg,phi=phi,
                             property=prop,MOOSE=a,Python=b,
                             relative_difference=abs(a-b)/max(abs(b),1e-300)))
    write_rows(directory/'comparison.csv',rows)
    maximum=max(row['relative_difference'] for row in rows)
    (directory/'summary.json').write_text(json.dumps(dict(number_of_values=len(rows),
        maximum_relative_difference=maximum,
        purpose='Implementation equivalence of shared MOOSE materials and independent Python evaluation',
        relative_numerical_tolerance=1e-12),indent=2)+'\n')
    # This is an implementation regression check, not publication agreement.
    if maximum>1e-12:
        raise RuntimeError(f'MOOSE/Python kinetic material mismatch: {maximum}')
    print(f'Material verification: {len(rows)} values; max relative difference {maximum:.3g}.')


def analyze_case(output='results'):
    directory=ROOT/output
    history,data,initial,raw=load_completed(directory)
    case=json.loads((directory/'case.json').read_text())
    r,t,c,phi=data['x']*1e6,data['T'],data['c'],data['phi']
    hab=alpha_beta_switch(t)
    alpha,beta=(1-hab)*(1-phi),hab*(1-phi)
    _,_,_,phi_eq=equilibrium(c,t)
    gamma_edge=crossing(r,phi,.75)
    ab_edge=crossing(r,hab,.5)
    phase_values={'gamma_edge_phi_0.75':gamma_edge,'alpha_beta_equal':ab_edge,
                  'phi_at_1250_um':float(np.interp(1250,r,phi)),
                  'phi_at_1900_um':float(np.interp(1900,r,phi))}
    source=read(ROOT/'reference/fig3_zr.csv')
    # Retain source points; no extrapolation beyond digitized coverage.
    model_at_source=np.interp(source['r_um'],r,c)
    errors=model_at_source-source['c_Zr']
    np.savetxt(directory/'zr_curve_comparison.csv',
        np.column_stack((source['r_um'],source['c_Zr'],model_at_source,errors)),delimiter=',',
        header='r_um,paper_c_Zr,calculated_c_Zr,signed_difference',comments='')
    comparisons=[]
    for radius in (500,1250,1900):
        target=float(np.interp(radius,source['r_um'],source['c_Zr']))
        value=float(np.interp(radius,r,c))
        comparisons.append(dict(quantity=f'c_at_{radius}_um',paper=target,calculated=value,
                                signed_difference=value-target,absolute_difference=abs(value-target),unit='1'))
    # Report each profile's actual minimum; do not hide a shifted dip by
    # searching only around the paper's approximately 990-um location.
    si=int(np.argmin(source['c_Zr']))
    mi=int(np.argmin(c))
    for name,target,value,unit in [('minimum_c',float(source['c_Zr'][si]),float(c[mi]),'1'),
                                  ('minimum_position_um',float(source['r_um'][si]),float(r[mi]),'um')]:
        comparisons.append(dict(quantity=name,paper=target,calculated=value,
                                signed_difference=value-target,absolute_difference=abs(value-target),unit=unit))
    with (ROOT/'reference/phase_targets.csv').open() as f:
        for row in csv.DictReader(f):
            target=float(row['paper']); value=phase_values[row['quantity']]
            comparisons.append(dict(quantity=row['quantity'],paper=target,calculated=value,
                                    signed_difference=value-target,absolute_difference=abs(value-target),unit=row['unit']))
    write_rows(directory/'paper_comparison.csv',comparisons)
    previous_path=ROOT.parent/'step1_5_kks_prescribed_T/results/final_profile.csv'
    previous_summary=ROOT.parent/'step1_5_kks_prescribed_T/results/summary.json'
    old=read(previous_path)
    previous_metadata=json.loads(previous_summary.read_text())
    if previous_metadata['end_time_s']!=float(history['time'][-1]):
        raise RuntimeError('Step1_5 and Step1_6 durations differ')
    old_c=np.interp(r,old['r_um'],old['c']); old_phi=np.interp(r,old['r_um'],old['phi'])
    delta_c,delta_phi=c-old_c,phi-old_phi
    np.savetxt(directory/'step1_5_comparison.csv',
        np.column_stack((r,old_c,c,delta_c,old_phi,phi,delta_phi)),delimiter=',',
        header='r_um,step1_5_c,step1_6_c,delta_c,step1_5_phi,step1_6_phi,delta_phi',comments='')
    # Fixed radial bands, descriptive RZ weighted averages; no success thresholds.
    zones=[]
    for name,lo,hi in [('inner',0,750),('middle',1150,1500),('outer',1800,2170)]:
        grid=np.r_[lo,r[(r>lo)&(r<hi)],hi]
        integral=lambda values: float(np.trapezoid(values*grid,grid)/((hi**2-lo**2)/2))
        value=integral(np.interp(grid,r,c)); old_value=integral(np.interp(grid,old['r_um'],old['c']))
        zones.append(dict(region=name,r_min_um=lo,r_max_um=hi,step1_5_c=old_value,
                          step1_6_c=value,change=value-old_value))
    write_rows(directory/'zone_changes.csv',zones)
    np.savetxt(directory/'final_profile.csv',np.column_stack((r,t,c,phi,alpha,beta,phi_eq,
        data['c_alpha_beta'],data['c_gamma'],data['w'])),delimiter=',',
        header='r_um,T_K,c,phi,eta_alpha,eta_beta,phi_equilibrium,c_alpha_beta,c_gamma,w',comments='')
    final_flux=flux_table(data,case['thermal_scale'])
    np.savetxt(directory/'flux_profile.csv',final_flux,delimiter=',',header=FLUX_HEADER,comments='')
    initial_data=np.empty(len(initial),dtype=data.dtype)
    for key,source_key in [('x','r_m'),('c','c'),('phi','phi'),('c_alpha_beta','c_alpha_beta'),
                           ('c_gamma','c_gamma'),('w','w'),('T','T')]:
        initial_data[key]=initial[source_key]
    for key in set(data.dtype.names)-{'x','c','phi','c_alpha_beta','c_gamma','w','T'}:
        initial_data[key]=0
    np.savetxt(directory/'initial_flux_profile.csv',flux_table(initial_data,case['thermal_scale']),
               delimiter=',',header=FLUX_HEADER,comments='')
    flux_samples=[]
    for radius in (500,1250,1900):
        flux_samples.append(dict(r_um=radius,
            J_chemical_m_s=float(np.interp(radius,final_flux[:,0],final_flux[:,6])),
            J_thermal_m_s=float(np.interp(radius,final_flux[:,0],final_flux[:,10])),
            J_total_m_s=float(np.interp(radius,final_flux[:,0],final_flux[:,11]))))
    report=dict(case=case,final_profile_file=raw.name,end_time_s=float(history['time'][-1]),
        accepted_steps=len(history)-1,
        max_relative_mass_error=float(np.max(np.abs(history['mass']/history['mass'][0]-1))),
        initial_mass_relative_error=float(abs(history['mass'][0]/(C0*np.pi*RADIUS**2)-1)),
        c_min_history=float(history['c_min'].min()),c_max_history=float(history['c_max'].max()),
        phi_min_history=float(history['phi_min'].min()),phi_max_history=float(history['phi_max'].max()),
        maximum_phi_overshoot=max(0,float(history['phi_max'].max()-1),float(-history['phi_min'].min())),
        fixed_temperature_error_K=float(np.max(np.abs(t-initial['T']))),
        center_c=float(c[0]),surface_c=float(c[-1]),
        c_min_final=float(c[mi]),c_min_position_um=float(r[mi]),c_max_final=float(c.max()),
        gamma_edge_um=gamma_edge,
        alpha_beta_edge_um=ab_edge,kks=kks_checks(data),paper_comparisons=comparisons,
        curve_comparison=dict(points=len(source),r_min_um=float(source['r_um'][0]),
            r_max_um=float(source['r_um'][-1]),rms_difference=float(np.sqrt(np.mean(errors**2))),
            max_absolute_difference=float(np.max(np.abs(errors)))),
        step1_5_comparison=dict(max_c_difference=float(np.max(np.abs(delta_c))),
            max_phi_difference=float(np.max(np.abs(delta_phi))),zone_changes=zones),
        final_flux_samples=flux_samples,
        limitations='Fixed end-of-life T; unreported duration assumed 284 EFPD; adopted Plan thermal signs; no optimized modifiers.',
        previous_profile_sha256=hashlib.sha256(previous_path.read_bytes()).hexdigest())
    files=[ROOT/'step1_6.i',*sorted((ROOT/'inputs').glob('*.i')),
           *sorted((ROOT/'scripts').glob('*.py')),ROOT/'reference/fig3_zr.csv',
           ROOT/'reference/temperature_smoothing.json',ROOT/'reference/phase_targets.csv']
    files+=[ROOT.parent/'step1_1_thermo/scripts/free_energies.py',
            ROOT.parent/'step1_2_gamma_kinetics/scripts/gamma_mobilities.py']
    report['input_sha256']={str(p.relative_to(ROOT.parents[3])):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (directory/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(output,': center c =',report['center_c'],'gamma marker =',gamma_edge,
          'µm; max mass error =',report['max_relative_mass_error'],flush=True)
    for row in comparisons[:5]: print(row)
    return report


def compare_refinement():
    coarse=read(ROOT/'results/final_profile.csv')
    fine=read(ROOT/'results/refinement/final_profile.csv')
    a=json.loads((ROOT/'results/summary.json').read_text())
    b=json.loads((ROOT/'results/refinement/summary.json').read_text())
    comparison={}
    for field in ('c','phi'):
        error=np.interp(coarse['r_um'],fine['r_um'],fine[field])-coarse[field]
        comparison[field]=dict(max_difference=float(np.max(np.abs(error))),
                               rms_difference=float(np.sqrt(np.mean(error**2))))
    for key in ('center_c','surface_c','c_min_final','c_min_position_um','gamma_edge_um','alpha_beta_edge_um'):
        comparison[key]=dict(baseline=a[key],refined=b[key],difference=b[key]-a[key])
    (ROOT/'results/refinement_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
    print('Refinement:',json.dumps(comparison))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zero-thermal',action='store_true')
    parser.add_argument('--refine',action='store_true')
    parser.add_argument('--materials-only',action='store_true')
    args=parser.parse_args()
    if args.materials_only:
        material_checks()
        return
    analyze_case()
    if args.zero_thermal:
        control=analyze_case('results/zero_thermal')
        # Numerical regression against Step1_5; not agreement with a paper.
        diff=control['step1_5_comparison']
        if max(diff['max_c_difference'],diff['max_phi_difference'])>1e-9:
            raise RuntimeError('Zero thermal-flux control does not recover Step1_5')
    if args.refine:
        analyze_case('results/refinement')
        compare_refinement()


if __name__=='__main__':
    main()
