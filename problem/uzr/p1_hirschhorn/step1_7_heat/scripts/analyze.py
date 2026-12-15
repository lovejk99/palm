"""Analyze completed Step1_7 cases and heat checks; no simulation or plotting."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode=True
import numpy as np
from diagnostics import read,load_completed,profile_at_time,crossing,crossings,kks_checks
from kinetics import evaluate,flux_table,FLUX_HEADER
from thermodynamics import RADIUS,C0,equilibrium,alpha_beta_switch
from heat import BURNUPS,B_END,END_TIME,POWER,SURFACE_T,conductivity,power_density,homogeneous_profile,correction
ROOT=Path(__file__).resolve().parents[1]


def write_rows(path,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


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
                                    signed_difference=None if value is None else value-target,
                                    absolute_difference=None if value is None else abs(value-target),unit=row['unit']))
    write_rows(directory/'paper_comparison.csv',comparisons)
    previous_path=ROOT.parent/'step1_6_thermotransport/results/final_profile.csv'
    previous_summary=ROOT.parent/'step1_6_thermotransport/results/summary.json'
    old=read(previous_path)
    previous_metadata=json.loads(previous_summary.read_text())
    if previous_metadata['end_time_s']!=float(history['time'][-1]):
        raise RuntimeError('Step1_6 and Step1_7 durations differ')
    old_c=np.interp(r,old['r_um'],old['c']); old_phi=np.interp(r,old['r_um'],old['phi'])
    delta_c,delta_phi=c-old_c,phi-old_phi
    np.savetxt(directory/'step1_6_comparison.csv',
        np.column_stack((r,old_c,c,delta_c,old_phi,phi,delta_phi)),delimiter=',',
        header='r_um,step1_6_c,step1_7_c,delta_c,step1_6_phi,step1_7_phi,delta_phi',comments='')
    # Fixed radial bands, descriptive RZ weighted averages; no success thresholds.
    zones=[]
    for name,lo,hi in [('inner',0,750),('middle',1150,1500),('outer',1800,2170)]:
        grid=np.r_[lo,r[(r>lo)&(r<hi)],hi]
        integral=lambda values: float(np.trapezoid(values*grid,grid)/((hi**2-lo**2)/2))
        value=integral(np.interp(grid,r,c)); old_value=integral(np.interp(grid,old['r_um'],old['c']))
        zones.append(dict(region=name,r_min_um=lo,r_max_um=hi,step1_6_c=old_value,
                          step1_7_c=value,change=value-old_value))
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
        maximum_temperature_change_from_initial_K=float(np.max(np.abs(t-initial['T']))),
        center_c=float(c[0]),surface_c=float(c[-1]),
        c_min_final=float(c[mi]),c_min_position_um=float(r[mi]),c_max_final=float(c.max()),
        gamma_edge_um=gamma_edge,
        alpha_beta_edge_um=ab_edge,phase_marker_crossings_um=dict(
            gamma=crossings(r,phi,.75),alpha_beta=crossings(r,hab,.5)),kks=kks_checks(data),paper_comparisons=comparisons,
        curve_comparison=dict(points=len(source),r_min_um=float(source['r_um'][0]),
            r_max_um=float(source['r_um'][-1]),rms_difference=float(np.sqrt(np.mean(errors**2))),
            max_absolute_difference=float(np.max(np.abs(errors)))),
        step1_6_comparison=dict(max_c_difference=float(np.max(np.abs(delta_c))),
            max_phi_difference=float(np.max(np.abs(delta_phi))),zone_changes=zones),
        final_flux_samples=flux_samples,
        limitations='Quasi-steady heat balance; unreported duration assumed 284 EFPD; adopted Plan thermal signs; no optimized modifiers. Fig. 6 uses optimized modifiers and is temperature-trend context.',
        previous_profile_sha256=hashlib.sha256(previous_path.read_bytes()).hexdigest())
    report.update(heat_analysis(directory,history))
    files=[ROOT/'step1_7.i',*sorted((ROOT/'inputs').glob('*.i')),
           *sorted((ROOT/'scripts').glob('*.py')),ROOT/'reference/fig3_zr.csv',
           ROOT/'reference/temperature_smoothing.json',ROOT/'reference/phase_targets.csv',
           ROOT/'reference/heat_sources.json',ROOT/'reference/fig6_digitization.json',*sorted((ROOT/'reference').glob('fig6_*temperature.csv'))]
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
    for field in ('c','phi','T_K'):
        error=np.interp(coarse['r_um'],fine['r_um'],fine[field])-coarse[field]
        comparison[field]=dict(max_difference=float(np.max(np.abs(error))),
                               rms_difference=float(np.sqrt(np.mean(error**2))))
    for key in ('center_c','surface_c','c_min_final','c_min_position_um','gamma_edge_um','alpha_beta_edge_um','final_center_T_C','maximum_center_T_C'):
        comparison[key]=dict(baseline=a[key],refined=b[key],difference=None if a[key] is None or b[key] is None else b[key]-a[key])
    (ROOT/'results/refinement_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
    print('Refinement:',json.dumps(comparison))


def heat_balance(data,b):
    """Reassemble the RZ heat weak form; expose boundary reaction and FE gradient."""
    x=data['x'];dx=np.diff(x);grad=np.diff(data['T'])/dx
    residual=np.zeros(len(x));power=0.
    kmin=np.inf;kmax=-np.inf
    for xi in (-1/np.sqrt(3),1/np.sqrt(3)):
        left,right=(1-xi)/2,(1+xi)/2
        r=left*x[:-1]+right*x[1:]
        t=left*data['T'][:-1]+right*data['T'][1:]
        c=left*data['c'][:-1]+right*data['c'][1:]
        k=conductivity(c,t,b);q=power_density(c,b);weight=dx/2*2*np.pi*r
        residual[:-1]+=weight*(-k*grad/dx-q*left)
        residual[1:]+=weight*(k*grad/dx-q*right)
        power+=float(np.dot(weight,q))
        kmin=min(kmin,float(k.min()));kmax=max(kmax,float(k.max()))
    surface_gradient_power=-2*np.pi*x[-1]*conductivity(data['c'][-1],data['T'][-1],b)*grad[-1]
    return dict(integrated_source_W_m=power,boundary_reaction_W_m=float(-residual[-1]),
        max_free_node_residual_W_m=float(np.max(np.abs(residual[:-1]))),
        relative_free_node_residual=float(np.max(np.abs(residual[:-1]))/power),
        surface_gradient_power_W_m=float(surface_gradient_power),
        surface_gradient_relative_difference=float(surface_gradient_power/power-1),
        conductivity_min_W_m_K=kmin,conductivity_max_W_m_K=kmax)


def heat_analysis(directory,history):
    with (ROOT/'reference/fig6_centers.csv').open() as f:
        source_centers=list(csv.DictReader(f))
    rows=[];profiles=[];balances=[]
    for i,b in enumerate(BURNUPS):
        time=float(b/B_END*END_TIME)
        raw=profile_at_time(directory,history,time)
        p=read(raw)
        source=read(ROOT/f'reference/fig6_{"abcd"[i]}_temperature.csv')
        modeled=np.interp(source['r_um'],p['x']*1e6,p['T'])-273.15
        differences=modeled-source['T_C']
        np.savetxt(directory/f'fig6_{"abcd"[i]}_comparison.csv',
            np.column_stack((source['r_um'],source['T_C'],modeled,differences)),delimiter=',',
            header='r_um,source_T_C,calculated_T_C,signed_difference_K',comments='')
        source_center=float(source_centers[i]['T_C'])
        frozen=float(homogeneous_profile(0,b)-273.15)
        rows.append(dict(burnup=float(b),time_s=time,center_T_C=float(p['T'][0]-273.15),
            source_Fig6_center_C=source_center,center_difference_K=float(p['T'][0]-273.15-source_center),
            frozen_center_C=frozen,source_points=len(source),
            curve_rms_difference_K=float(np.sqrt(np.mean(differences**2))),
            curve_max_absolute_difference_K=float(np.max(np.abs(differences))),
            center_c=float(p['c'][0]),surface_c=float(p['c'][-1]),raw_profile=raw.name))
        heat=heat_balance(p,b);heat.update(burnup=float(b),time_s=time)
        balances.append(heat)
        for j in range(len(p)):
            profiles.append((b,time,p['x'][j]*1e6,p['T'][j],p['c'][j],p['phi'][j],
                             conductivity(p['c'][j],p['T'][j],b),power_density(p['c'][j],b)))
    write_rows(directory/'burnup_comparison.csv',rows)
    write_rows(directory/'heat_balance.csv',balances)
    np.savetxt(directory/'burnup_profiles.csv',profiles,delimiter=',',
        header='burnup,time_s,r_um,T_K,c,phi,k_W_m_K,qdot_W_m3',comments='')
    expected=POWER*(1-history['burnup'])*(1.248345-1.128840*.22)
    reduced=POWER*(1-history['burnup'])
    np.savetxt(directory/'thermal_history.csv',np.column_stack((history['time'],history['burnup'],
        history['center_T']-273.15,history['center_c'],history['linear_power'],expected,
        history['linear_power']/reduced-1,correction(history['burnup']))),delimiter=',',
        header='time_s,burnup,center_T_C,center_c,linear_power_W_m,rounded_fit_power_W_m,relative_difference_from_nominal,k_c',comments='')
    peak=int(np.argmax(history['center_T']))
    source3=read(ROOT/'reference/fig3_temperature_pixels.csv')
    final=read(profile_at_time(directory,history,END_TIME))
    temp3=np.interp(source3['r_um'],final['x']*1e6,final['T'])-273.15
    np.savetxt(directory/'fig3_temperature_comparison.csv',
        np.column_stack((source3['r_um'],source3['T_C'],temp3,temp3-source3['T_C'])),delimiter=',',
        header='r_um,source_T_C,calculated_T_C,signed_difference_K',comments='')
    return dict(burnup_temperatures=rows,heat_balances=balances,
        maximum_relative_power_error_including_fit_rounding=float(np.max(np.abs(history['linear_power']/expected-1))),
        printed_fit_at_initial_composition=1.248345-1.128840*.22,
        maximum_center_T_C=float(history['center_T'][peak]-273.15),
        peak_temperature_time_s=float(history['time'][peak]),peak_temperature_burnup=float(history['burnup'][peak]),
        final_center_T_C=float(final['T'][0]-273.15),
        fig3_temperature_rms_difference_K=float(np.sqrt(np.mean((temp3-source3['T_C'])**2))),
        fig3_temperature_max_absolute_difference_K=float(np.max(np.abs(temp3-source3['T_C']))))


def heat_checks():
    directory=ROOT/'results/heat_checks';rows=[]
    for i,b in enumerate(BURNUPS):
        p=read(directory/f'frozen_{i}_profile_0001.csv')
        history=read(directory/f'frozen_{i}.csv')
        if len(history)!=2 or history['time'][-1]!=1:
            raise RuntimeError('Incomplete stationary heat solve')
        expected=homogeneous_profile(p['x'],b)
        error=p['T']-expected
        rows.append(dict(case=f'frozen_{i}',burnup=float(b),center_MOOSE_C=float(p['T'][0]-273.15),
            center_independent_C=float(expected[0]-273.15),
            max_profile_difference_K=float(np.max(np.abs(error))),
            linear_power_W_m=float(history['linear_power'][-1]),
            independent_power_W_m=float(power_density(.22,b)*np.pi*RADIUS**2)))
        np.savetxt(directory/f'frozen_{i}_comparison.csv',np.column_stack((p['x']*1e6,p['T'],expected,error)),
            delimiter=',',header='r_um,MOOSE_T_K,independent_T_K,signed_difference_K',comments='')
    p=read(directory/'constant_profile_0001.csv');history=read(directory/'constant.csv')
    expected=SURFACE_T+1e9*(RADIUS**2-p['x']**2)/(4*25)
    rows.append(dict(case='constant',burnup=0,center_MOOSE_C=float(p['T'][0]-273.15),
        center_independent_C=float(expected[0]-273.15),max_profile_difference_K=float(np.max(np.abs(p['T']-expected))),
        linear_power_W_m=float(history['linear_power'][-1]),independent_power_W_m=float(1e9*np.pi*RADIUS**2)))
    write_rows(directory/'comparison.csv',rows)
    (directory/'summary.json').write_text(json.dumps(dict(cases=rows,
        purpose='Numerical heat-operator and material checks, independent of publication agreement.'),indent=2)+'\n')
    for row in rows:
        print(row)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine',action='store_true')
    parser.add_argument('--checks-only',action='store_true')
    args=parser.parse_args()
    if args.checks_only:
        heat_checks()
        return
    analyze_case()
    if args.refine:
        analyze_case('results/refinement')
        compare_refinement()


if __name__=='__main__':
    main()
