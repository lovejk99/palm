"""Analyze completed Step1_8 cases, material probes and controls; no simulation or plotting."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode=True
import numpy as np
from diagnostics import read,load_completed,profile_at_time,crossing,crossings,kks_checks
from kinetics import evaluate,flux_table,effective,FLUX_HEADER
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
    source=read(ROOT/'reference/fig4_zr.csv')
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
    # Save both actual minima. The source trough is nearly flat; report its
    # near-minimum interval separately rather than treating one argmin as unique.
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
    previous_path=ROOT.parent/'step1_7_heat/results/final_profile.csv'
    previous_summary=ROOT.parent/'step1_7_heat/results/summary.json'
    old=read(previous_path)
    previous_metadata=json.loads(previous_summary.read_text())
    if previous_metadata['end_time_s']!=float(history['time'][-1]):
        raise RuntimeError('Step1_7 and Step1_8 durations differ')
    old_c=np.interp(r,old['r_um'],old['c']); old_phi=np.interp(r,old['r_um'],old['phi'])
    delta_c,delta_phi=c-old_c,phi-old_phi
    np.savetxt(directory/'step1_7_comparison.csv',
        np.column_stack((r,old_c,c,delta_c,old_phi,phi,delta_phi)),delimiter=',',
        header='r_um,step1_7_c,step1_8_c,delta_c,step1_7_phi,step1_8_phi,delta_phi',comments='')
    # Fixed radial bands, descriptive RZ weighted averages; no success thresholds.
    zones=[]
    for name,lo,hi in [('inner',0,750),('middle',1150,1500),('outer',1800,2170)]:
        grid=np.r_[lo,r[(r>lo)&(r<hi)],hi]
        integral=lambda values: float(np.trapezoid(values*grid,grid)/((hi**2-lo**2)/2))
        value=integral(np.interp(grid,r,c)); old_value=integral(np.interp(grid,old['r_um'],old['c']))
        zones.append(dict(region=name,r_min_um=lo,r_max_um=hi,step1_7_c=old_value,
                          step1_8_c=value,change=value-old_value))
    write_rows(directory/'zone_changes.csv',zones)
    np.savetxt(directory/'final_profile.csv',np.column_stack((r,t,c,phi,alpha,beta,phi_eq,
        data['c_alpha_beta'],data['c_gamma'],data['w'])),delimiter=',',
        header='r_um,T_K,c,phi,eta_alpha,eta_beta,phi_equilibrium,c_alpha_beta,c_gamma,w',comments='')
    final_flux=flux_table(data,case['thermal_scale'],**case['modifiers'])
    np.savetxt(directory/'flux_profile.csv',final_flux,delimiter=',',header=FLUX_HEADER,comments='')
    initial_data=np.empty(len(initial),dtype=data.dtype)
    for key,source_key in [('x','r_m'),('c','c'),('phi','phi'),('c_alpha_beta','c_alpha_beta'),
                           ('c_gamma','c_gamma'),('w','w'),('T','T')]:
        initial_data[key]=initial[source_key]
    for key in set(data.dtype.names)-{'x','c','phi','c_alpha_beta','c_gamma','w','T'}:
        initial_data[key]=0
    np.savetxt(directory/'initial_flux_profile.csv',flux_table(initial_data,case['thermal_scale'],**case['modifiers']),
               delimiter=',',header=FLUX_HEADER,comments='')
    flux_samples=[]
    for radius in (500,1250,1900):
        flux_samples.append(dict(r_um=radius,
            J_chemical_m_s=float(np.interp(radius,final_flux[:,0],final_flux[:,6])),
            J_thermal_m_s=float(np.interp(radius,final_flux[:,0],final_flux[:,10])),
            J_total_m_s=float(np.interp(radius,final_flux[:,0],final_flux[:,11]))))
    phi_peak_index=int(np.argmax(history['phi_max']))
    phi_peak_profile=read(profile_at_time(directory,history,float(history['time'][phi_peak_index])))
    report=dict(case=case,phase_maximum_time_s=float(history['time'][phi_peak_index]),
        phase_maximum_radius_um=float(phi_peak_profile['x'][np.argmax(phi_peak_profile['phi'])]*1e6),final_profile_file=raw.name,end_time_s=float(history['time'][-1]),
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
        step1_7_comparison=dict(max_c_difference=float(np.max(np.abs(delta_c))),
            max_phi_difference=float(np.max(np.abs(delta_phi))),zone_changes=zones),
        final_flux_samples=flux_samples,
        limitations='Quasi-steady heat balance; duration assumed 284 EFPD; adopted thermal signs and gamma modifier interpretation; source curves and resolved PIE subset are graphically extracted.',
        previous_profile_sha256=hashlib.sha256(previous_path.read_bytes()).hexdigest())
    report.update(heat_analysis(directory,history))
    report.update(optimized_analysis(directory,history,data,case))
    files=[ROOT/'step1_8.i',*sorted((ROOT/'inputs').glob('*.i')),
           *sorted((ROOT/'scripts').glob('*.py')),ROOT/'reference/fig4_zr.csv',
           ROOT/'reference/phase_targets.csv',ROOT/'reference/modifiers.json',
           ROOT/'reference/heat_sources.json',*sorted((ROOT/'reference').glob('*digitization.json')),*sorted((ROOT/'reference').glob('*.csv'))]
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
                               rms_difference=float(np.sqrt(np.mean(error**2))),
                               radius_of_max_difference_um=float(coarse['r_um'][np.argmax(np.abs(error))]))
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
    source3=read(ROOT/'reference/fig4_temperature.csv')
    final=read(profile_at_time(directory,history,END_TIME))
    temp3=np.interp(source3['r_um'],final['x']*1e6,final['T'])-273.15
    np.savetxt(directory/'fig4_temperature_comparison.csv',
        np.column_stack((source3['r_um'],source3['T_C'],temp3,temp3-source3['T_C'])),delimiter=',',
        header='r_um,source_T_C,calculated_T_C,signed_difference_K',comments='')
    return dict(burnup_temperatures=rows,heat_balances=balances,
        maximum_relative_power_error_including_fit_rounding=float(np.max(np.abs(history['linear_power']/expected-1))),
        printed_fit_at_initial_composition=1.248345-1.128840*.22,
        maximum_center_T_C=float(history['center_T'][peak]-273.15),
        peak_temperature_time_s=float(history['time'][peak]),peak_temperature_burnup=float(history['burnup'][peak]),
        final_center_T_C=float(final['T'][0]-273.15),
        fig4_temperature_rms_difference_K=float(np.sqrt(np.mean((temp3-source3['T_C'])**2))),
        fig4_temperature_max_absolute_difference_K=float(np.max(np.abs(temp3-source3['T_C']))))


def curve_l2(radius,calculated,source_radius,source_values):
    """Exact integral for squared differences between piecewise-linear profiles."""
    lo,hi=max(radius[0],source_radius[0]),min(radius[-1],source_radius[-1])
    grid=np.unique(np.r_[lo,hi,radius[(radius>lo)&(radius<hi)],source_radius[(source_radius>lo)&(source_radius<hi)]])
    model=np.interp(grid,radius,calculated);source=np.interp(grid,source_radius,source_values)
    error=model-source;dx=np.diff(grid)*1e-6
    square=lambda a:float(np.sum(dx*(a[:-1]**2+a[:-1]*a[1:]+a[1:]**2)/3))
    integral=square(error)
    return dict(r_min_um=float(lo),r_max_um=float(hi),L2_sqrt_m=float(np.sqrt(integral)),
                radial_RMS=float(np.sqrt(integral/((hi-lo)*1e-6))),relative_L2=float(np.sqrt(integral/square(source))))


def optimized_analysis(directory,history,data,case):
    r=data['x']*1e6;c=data['c'];mods=case['modifiers']
    source=read(ROOT/'reference/fig4_zr.csv');pie=read(ROOT/'reference/fig4_pie.csv')
    pred=np.interp(pie['r_um'],r,c);error=pred-pie['c_Zr']
    np.savetxt(directory/'pie_comparison.csv',np.column_stack((pie['r_um'],pie['c_Zr'],pred,error)),delimiter=',',
               header='r_um,pie_c_Zr,calculated_c_Zr,signed_difference',comments='')
    d,q=effective(data,**mods)
    np.savetxt(directory/'effective_gamma_profile.csv',np.column_stack((r,data['c_gamma'],d,q,d/5,5*q)),delimiter=',',
        header='r_um,c_gamma,D_gamma_m2_s,Q_gamma_kJ_mol,D_with_chemical_division_m2_s,Q_with_chemical_division_kJ_mol',comments='')
    coefficients=[]
    for label,key,model in [('a','D_m2_s',d),('b','Q_kJ_mol',q)]:
        source7=read(ROOT/f'reference/fig7_{label}.csv');model7=np.interp(source7['r_um'],r,model)
        np.savetxt(directory/f'fig7_{label}_comparison.csv',np.column_stack((source7['r_um'],source7[key],model7,model7-source7[key])),delimiter=',',
            header=f'r_um,paper_{key},calculated_{key},signed_difference',comments='')
        for radius in (50,500,950,1200,1600,2100):
            target=float(np.interp(radius,source7['r_um'],source7[key]));value=float(np.interp(radius,r,model))
            coefficients.append(dict(quantity=key,r_um=radius,source=target,calculated=value,difference=value-target))
    write_rows(directory/'effective_gamma_samples.csv',coefficients)
    # Evaluate the full saved history so the burnup dependence can be inspected.
    evolution=[]
    for i,time in enumerate(history['time']):
        p=read(profile_at_time(directory,history,float(time)))
        dd,qq=effective(p,**mods);x=p['x'];radius=x[-1]
        evolution.append((time,history['burnup'][i]*100,np.trapezoid(dd,x)/radius,
            np.trapezoid(qq,x)/radius,2*np.trapezoid(dd*x,x)/radius**2,2*np.trapezoid(qq*x,x)/radius**2))
    evolution=np.asarray(evolution)
    np.savetxt(directory/'effective_gamma_history.csv',evolution,delimiter=',',
        header='time_s,burnup_at_percent,D_dr_m2_s,Q_dr_kJ_mol,D_RZ_m2_s,Q_RZ_kJ_mol',comments='')
    for label,key,columns in [('c','D_m2_s',(2,4)),('d','Q_kJ_mol',(3,5))]:
        source7=read(ROOT/f'reference/fig7_{label}.csv');x=source7['burnup_at_percent']
        dr=np.interp(x,evolution[:,1],evolution[:,columns[0]]);rz=np.interp(x,evolution[:,1],evolution[:,columns[1]])
        np.savetxt(directory/f'fig7_{label}_comparison.csv',np.column_stack((x,source7[key],dr,rz,dr-source7[key],rz-source7[key])),
            delimiter=',',header=f'burnup_at_percent,source_{key},dr_{key},RZ_{key},dr_difference,RZ_difference',comments='')
    with (ROOT/'reference/fig6_zr_centers.csv').open() as f:
        centers=list(csv.DictReader(f))
    center_rows=[]
    for row in centers:
        b=float(row['burnup']);time=b/B_END*END_TIME;p=read(profile_at_time(directory,history,time))
        target=float(row['c_Zr']);value=float(p['c'][0])
        center_rows.append(dict(burnup=b,time_s=time,source_c=target,calculated_c=value,difference=value-target))
    write_rows(directory/'center_composition_comparison.csv',center_rows)
    f4min=float(source['c_Zr'].min());lowest=source['r_um'][source['c_Zr']<=f4min+.002]
    return dict(curve_L2=curve_l2(r,c,source['r_um'],source['c_Zr']),
        pie_comparison=dict(points=len(pie),r_min_um=float(pie['r_um'].min()),r_max_um=float(pie['r_um'].max()),
            point_RMSE=float(np.sqrt(np.mean(error**2))),mean_signed_difference=float(error.mean()),
            normalization='Point RMSE over the resolved graphical star subset; no statistical measurement uncertainty assumed.'),
        low_concentration_crossings_um=crossings(r,c,.02),source_low_concentration_crossings_um=crossings(source['r_um'],source['c_Zr'],.02),
        source_minimum_near_flat_range_um=[float(lowest.min()),float(lowest.max())],
        source_flat_range_note='Source coordinates within approximately one vertical pixel (0.002 fraction) of its minimum.',
        effective_gamma_final_averages=dict(D_dr_m2_s=float(evolution[-1,2]),Q_dr_kJ_mol=float(evolution[-1,3]),
            D_RZ_m2_s=float(evolution[-1,4]),Q_RZ_kJ_mol=float(evolution[-1,5])),
        effective_gamma_samples=coefficients,center_composition_comparison=center_rows)


def material_checks():
    directory=ROOT/'results/material_checks';config=json.loads((directory/'states.json').read_text());rows=[]
    props=['beta_U_gamma','beta_Zr_gamma','M_li_gamma','M_c','M_T_alpha','M_T_beta','M_T_gamma','M_T']
    for mode,modifiers in config['modes'].items():
        for i,(temp,ca,cg,phi) in enumerate(config['states']):
            actual=read(directory/f'{mode}_{i}_values_0000.csv')[0];expected=evaluate(ca,cg,phi,temp,**modifiers)
            for prop in props:
                a,b=float(actual[prop]),float(expected[prop]);rows.append(dict(mode=mode,state=i,property=prop,
                    MOOSE=a,Python=b,relative_difference=abs(a-b)/max(abs(b),1e-300)))
    write_rows(directory/'comparison.csv',rows);maximum=max(row['relative_difference'] for row in rows)
    (directory/'summary.json').write_text(json.dumps(dict(values=len(rows),maximum_relative_difference=maximum),indent=2)+'\n')
    if maximum>1e-12: raise RuntimeError(f'MOOSE/Python material implementation mismatch: {maximum}')
    print(len(rows),'material values; maximum relative difference',maximum)


def unit_control():
    a=read(ROOT/'results/unit_control/check_profile_0001.csv')
    previous=ROOT.parent/'step1_7_heat/results/jacobian/check_profile_0001.csv';b=read(previous)
    if not np.array_equal(a['x'],b['x']): raise RuntimeError('Unit control mesh differs from Step1_7')
    report={key:dict(max_absolute_difference=float(np.max(np.abs(a[key]-b[key]))),
        relative_max_difference=float(np.max(np.abs(a[key]-b[key]))/max(np.max(np.abs(b[key])),1)))
        for key in ('c','phi','w','c_alpha_beta','c_gamma','T')}
    (ROOT/'results/unit_control/comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    if max(value['relative_max_difference'] for value in report.values())>1e-9:
        raise RuntimeError('Unit modifiers do not recover the Step1_7 short-run control')
    print('Unit control differences:',report)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine',action='store_true')
    parser.add_argument('--literal',action='store_true',help='Also analyze the chemical-only gamma interpretation')
    parser.add_argument('--materials-only',action='store_true')
    parser.add_argument('--unit-control-only',action='store_true')
    args=parser.parse_args()
    if args.materials_only: material_checks();return
    if args.unit_control_only: unit_control();return
    analyze_case()
    if args.refine:
        analyze_case('results/refinement');compare_refinement()
    if args.literal: analyze_case('results/chemical_only')


if __name__=='__main__':
    main()
