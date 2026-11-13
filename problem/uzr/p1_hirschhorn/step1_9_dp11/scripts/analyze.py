"""Analyze saved DP-11 and DP-81 study outputs; no solver, extraction, or figures."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import numpy as np
from config import ROOT,PINS,CASES,STUDIES,directory
from diagnostics import read,load_completed,profile_at_time,crossing,crossings,kks_checks
from thermodynamics import RADIUS,C0,alpha_beta_switch
from heat import conductivity,power_density,homogeneous_profile,correction
from kinetics import flux_table,FLUX_HEADER
from comparison import curve_l2


def write_rows(path, rows):
    with path.open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def heat_balance(data,b,pin):
    x = data['x'];dx = np.diff(x);grad = np.diff(data['T'])/dx
    residual = np.zeros(len(x));power = 0.
    kmin,kmax = np.inf,-np.inf
    for xi in (-1/np.sqrt(3),1/np.sqrt(3)):
        left,right = (1-xi)/2,(1+xi)/2
        r = left*x[:-1]+right*x[1:]
        t = left*data['T'][:-1]+right*data['T'][1:]
        c = left*data['c'][:-1]+right*data['c'][1:]
        k,q = conductivity(c,t,b),power_density(c,b,pin)
        weight = dx/2*2*np.pi*r
        residual[:-1] += weight*(-k*grad/dx-q*left)
        residual[1:] += weight*(k*grad/dx-q*right)
        power += float(np.dot(weight,q))
        kmin,kmax = min(kmin,float(k.min())),max(kmax,float(k.max()))
    surface = -2*np.pi*x[-1]*conductivity(data['c'][-1],data['T'][-1],b)*grad[-1]
    return dict(integrated_source_W_m=power,boundary_reaction_W_m=float(-residual[-1]),
                relative_free_node_residual=float(np.max(np.abs(residual[:-1]))/power),
                surface_gradient_power_W_m=float(surface),surface_gradient_relative_difference=float(surface/power-1),
                conductivity_min_W_m_K=kmin,conductivity_max_W_m_K=kmax)


def source_comparison(out,profile,summary,source_root,figure):
    r = profile['r_um']
    norms,source_hashes = {},{}
    mappings = dict(zr=('c_Zr','c'),alpha=('fraction','eta_alpha'),
                    beta=('fraction','eta_beta'),gamma=('fraction','phi'),temperature=('T_C','T_K'))
    curves = {}
    for name,(field,modeled) in mappings.items():
        path = source_root/f'{figure}_{name}.csv'
        source_hashes[str(path.relative_to(ROOT.parents[3]))] = hashlib.sha256(path.read_bytes()).hexdigest()
        source = read(path);curves[name] = source
        model = profile[modeled]-(273.15 if name=='temperature' else 0)
        values = np.interp(source['r_um'],r,model)
        np.savetxt(out/f'{name}_source_comparison.csv',np.column_stack((source['r_um'],source[field],values,values-source[field])),
                   delimiter=',',header='r_um,source,calculated,signed_difference',comments='')
        norms[name] = curve_l2(r,model,source['r_um'],source[field])
    source = curves['zr']
    pie_path = source_root/f'{figure}_pie.csv'
    pie = read(pie_path)
    source_hashes[str(pie_path.relative_to(ROOT.parents[3]))] = hashlib.sha256(pie_path.read_bytes()).hexdigest()
    values = np.interp(pie['r_um'],r,profile['c']);errors = values-pie['c_Zr']
    np.savetxt(out/'pie_comparison.csv',np.column_stack((pie['r_um'],pie['c_Zr'],values,errors)),
               delimiter=',',header='r_um,source,calculated,signed_difference',comments='')
    pie_report = dict(points=len(pie),r_min_um=float(pie['r_um'].min()),r_max_um=float(pie['r_um'].max()),
                      RMSE=float(np.sqrt(np.mean(errors**2))),mean_signed_difference=float(errors.mean()))
    for path in sorted(source_root.glob('*.json')):
        source_hashes[str(path.relative_to(ROOT.parents[3]))] = hashlib.sha256(path.read_bytes()).hexdigest()
    gamma = curves['gamma'];alpha = curves['alpha'];beta = curves['beta']
    lo = max(alpha['r_um'][0],beta['r_um'][0]);hi = min(alpha['r_um'][-1],beta['r_um'][-1])
    grid = np.unique(np.r_[lo,hi,alpha['r_um'],beta['r_um']]);grid = grid[(grid>=lo)&(grid<=hi)]
    delta = np.interp(grid,alpha['r_um'],alpha['fraction'])-np.interp(grid,beta['r_um'],beta['fraction'])
    # Only mixed alpha/beta locations define the thermal phase-transition marker.
    valid = (np.interp(grid,alpha['r_um'],alpha['fraction'])+np.interp(grid,beta['r_um'],beta['fraction']))>.1
    ab = crossings(grid[valid],delta[valid],0.)
    source_markers = dict(gamma_edge_um=crossing(gamma['r_um'],gamma['fraction'],.75),
                          alpha_beta_edge_um=ab[-1] if ab else None,
                          depleted_crossings_um=crossings(source['r_um'],source['c_Zr'],.02))
    brackets = []
    for name,curve,field,level in [('gamma',gamma,'fraction',.75),('Zr_0.02',source,'c_Zr',.02)]:
        for i in np.flatnonzero((curve[field][:-1]-level)*(curve[field][1:]-level)<0):
            x0,x1 = curve['r_um'][i:i+2];y0,y1 = curve[field][i:i+2]
            brackets.append(dict(marker=name,level=level,left_radius_um=float(x0),right_radius_um=float(x1),
                                  left_value=float(y0),right_value=float(y1),gap_um=float(x1-x0),
                                  interpolated_radius_um=float(x0+(level-y0)/(y1-y0)*(x1-x0))))
    write_rows(out/'source_marker_brackets.csv',brackets)
    row = lambda name,target,value,unit:dict(quantity=name,source=target,calculated=value,
                    signed_difference=None if value is None or target is None else value-target,unit=unit)
    comparisons = [row(key,source_markers[key],summary[key],'um') for key in ('gamma_edge_um','alpha_beta_edge_um')]
    for rad in (500,1250,1900):
        comparisons.append(row(f'Zr_at_{rad}_um',float(np.interp(rad,source['r_um'],source['c_Zr'])),
                               float(np.interp(rad,r,profile['c'])),'1'))
    comparisons.append(row('minimum_Zr',float(source['c_Zr'].min()),summary['minimum_c'],'1'))
    for i,(target,value) in enumerate(zip(source_markers['depleted_crossings_um'],summary['depleted_crossings_um'])):
        comparisons.append(row(f'c_0.02_crossing_{i}',target,value,'um'))
    write_rows(out/'paper_comparison.csv',comparisons)
    # Report the extent of near-minimum pixels, not a uniquely resolved source argmin.
    near = source['c_Zr']<=source['c_Zr'].min()+1/542.5
    return dict(source_curve_norms=norms,pie_comparison=pie_report,source_markers=source_markers,
                source_minimum_extent_um=[float(source['r_um'][near].min()),float(source['r_um'][near].max())],
                paper_comparisons=comparisons,source_marker_brackets=brackets,source_sha256=source_hashes)


def analyze_case(name,raw_dir=None,case=None):
    out = directory(name);out.mkdir(parents=True,exist_ok=True)
    raw_dir = Path(raw_dir or out)
    if case is None:
        case = json.loads((raw_dir/'case.json').read_text())
        pin = case['pin'];p = PINS[pin]
        recorded = case['pin_conditions']
        for key in ('surface_T_K','power_W_m','burnup_end','end_time_s'):
            if recorded[key] != p[key]:
                raise RuntimeError(f'Current {pin} configuration differs from saved run: {key}')
    else:
        case = dict(case);pin = case['pin'];p = PINS[pin]
    history,data,initial,raw = load_completed(raw_dir,expected_end=p['end_time_s'])
    if len(data)!=case['nx']+1:
        raise RuntimeError('Recorded mesh size differs from saved profile')
    r,t,c,phi = data['x']*1e6,data['T'],data['c'],data['phi']
    hab = alpha_beta_switch(t)
    np.savetxt(out/'final_profile.csv',np.column_stack((r,t,c,phi,(1-hab)*(1-phi),hab*(1-phi),
                data['c_alpha_beta'],data['c_gamma'],data['w'])),delimiter=',',
                header='r_um,T_K,c,phi,eta_alpha,eta_beta,c_alpha_beta,c_gamma,w',comments='')
    np.savetxt(out/'final_flux.csv',flux_table(data),delimiter=',',header=FLUX_HEADER,comments='')
    balances,profiles,centers = [],[],[]
    hashes = {str(path.relative_to(ROOT.parents[3])):hashlib.sha256(path.read_bytes()).hexdigest()
              for path in (raw,raw_dir/'optimized.csv',raw_dir/'initial_conditions.csv')}
    for b in p['burnups']:
        time = b/p['burnup_end']*p['end_time_s']
        path = profile_at_time(raw_dir,history,time)
        state = read(path);heat = heat_balance(state,b,pin)
        balances.append(dict(burnup=b,time_s=time,**heat))
        centers.append(dict(burnup=b,time_s=time,center_T_C=float(state['T'][0]-273.15),
                            center_c=float(state['c'][0]),frozen_center_T_C=float(homogeneous_profile(0,b,pin=pin)-273.15)))
        for row in state:
            profiles.append((b,time,row['x']*1e6,row['T'],row['c'],row['phi'],
                             conductivity(row['c'],row['T'],b),power_density(row['c'],b,pin)))
        hashes[str(path.relative_to(ROOT.parents[3]))] = hashlib.sha256(path.read_bytes()).hexdigest()
    write_rows(out/'heat_balance.csv',balances);write_rows(out/'burnup_centers.csv',centers)
    np.savetxt(out/'burnup_profiles.csv',profiles,delimiter=',',
               header='burnup,time_s,r_um,T_K,c,phi,k_W_m_K,qdot_W_m3',comments='')
    expected = p['power_W_m']*(1-history['burnup'])*(1.248345-1.128840*C0)
    np.savetxt(out/'thermal_history.csv',np.column_stack((history['time'],history['burnup'],
        history['center_T']-273.15,history['center_c'],history['linear_power'],expected,
        correction(history['burnup']),history['phi_min'],history['phi_max'])),delimiter=',',
        header='time_s,burnup,center_T_C,center_c,linear_power_W_m,rounded_fit_power_W_m,k_c,phi_min,phi_max',comments='')
    mi = int(np.argmin(c));peak = int(np.argmax(history['center_T']))
    summary = dict(case=case,pin_conditions=p,end_time_s=float(history['time'][-1]),accepted_steps=len(history)-1,
        center_c=float(c[0]),surface_c=float(c[-1]),minimum_c=float(c[mi]),minimum_radius_um=float(r[mi]),
        center_T_C=float(t[0]-273.15),maximum_center_T_C=float(history['center_T'][peak]-273.15),
        peak_temperature_burnup=float(history['burnup'][peak]),gamma_edge_um=crossing(r,phi,.75),
        alpha_beta_edge_um=crossing(r,hab,.5),depleted_crossings_um=crossings(r,c,.02),
        max_relative_mass_error=float(np.max(np.abs(history['mass']/history['mass'][0]-1))),
        initial_mass_relative_error=float(abs(history['mass'][0]/(C0*np.pi*RADIUS**2)-1)),
        c_min_history=float(history['c_min'].min()),c_max_history=float(history['c_max'].max()),
        phi_min_history=float(history['phi_min'].min()),phi_max_history=float(history['phi_max'].max()),
        T_min_history_K=float(history['T_min'].min()),T_max_history_K=float(history['T_max'].max()),
        max_relative_power_error=float(np.max(np.abs(history['linear_power']/expected-1))),
        kks=kks_checks(data),heat_balances=balances,burnup_centers=centers,
        raw_profile=str(raw.relative_to(ROOT.parents[3])),raw_sha256=hashes)
    source = ROOT/'reference' if pin=='dp11' else ROOT.parent/'step1_8_dp81/reference'
    summary.update(source_comparison(out,read(out/'final_profile.csv'),summary,source,'fig5' if pin=='dp11' else 'fig4'))
    files = [ROOT/'step1_9.i',*sorted((ROOT/'inputs').glob('*.i')),*sorted((ROOT/'scripts').glob('*.py'))]
    summary['analysis_input_sha256'] = {str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(name,': center Zr',summary['center_c'],'center T',summary['center_T_C'],'gamma marker',summary['gamma_edge_um'],flush=True)
    return summary


def study_comparison():
    baseline_dir = ROOT.parent/'step1_8_dp81/results'
    baseline = analyze_case('baseline',baseline_dir,dict(pin='dp81',nx=1000,dtmax_s=100000.,initial_dt_s=10.,source='Step1_8 saved baseline'))
    paired = analyze_case('paired_refinement',baseline_dir/'refinement',dict(pin='dp81',nx=2000,dtmax_s=50000.,initial_dt_s=5.,source='Step1_8 saved paired refinement'))
    summaries = {'baseline':baseline,'paired_refinement':paired}
    for name in STUDIES:
        summaries[name] = analyze_case(name)
    rows = []
    base = read(directory('baseline')/'final_profile.csv')
    for name,s in summaries.items():
        profile = read(directory(name)/'final_profile.csv')
        row = dict(case=name,nx=s['case']['nx'],dtmax_s=s['case']['dtmax_s'],initial_dt_s=s['case']['initial_dt_s'],
                   steps=s['accepted_steps'],center_c=s['center_c'],minimum_c=s['minimum_c'],
                   gamma_edge_um=s['gamma_edge_um'],alpha_beta_edge_um=s['alpha_beta_edge_um'],center_T_C=s['center_T_C'],
                   max_relative_mass_error=s['max_relative_mass_error'],phi_max=s['phi_max_history'],
                   source_Zr_radial_RMS=s['source_curve_norms']['zr']['radial_RMS'])
        for field in ('c','phi','T_K'):
            metrics = curve_l2(profile['r_um'],profile[field],base['r_um'],base[field])
            row[f'{field}_max_difference_vs_baseline'] = metrics['max_absolute_difference']
            row[f'{field}_RMS_vs_baseline'] = metrics['radial_RMS']
        rows.append(row)
    write_rows(ROOT/'results/dp81_studies/comparison.csv',rows)
    # Pairwise refinement differences are descriptions; adaptive steps do not imply a formal order.
    pairs = []
    for study,sequence in [('mesh',('mesh_500','baseline','mesh_2000')),
                           ('time',('baseline','time_half','time_quarter'))]:
        for a,b in zip(sequence,sequence[1:]):
            pa,pb = (read(directory(n)/'final_profile.csv') for n in (a,b))
            for field in ('c','phi','T_K'):
                pairs.append(dict(study=study,coarser=a,finer=b,field=field,
                                  **curve_l2(pb['r_um'],pb[field],pa['r_um'],pa[field])))
    write_rows(ROOT/'results/dp81_studies/pairwise_differences.csv',pairs)


def pin_comparison():
    old = json.loads((ROOT.parent/'step1_8_dp81/results/summary.json').read_text())
    new = json.loads((ROOT/'results/summary.json').read_text())
    rows = []
    for label,source,keys in [('DP-81',old,('c_min_final','c_min_position_um','final_center_T_C')),
                             ('DP-11',new,('minimum_c','minimum_radius_um','center_T_C'))]:
        pin = PINS[label.lower().replace('-','')]
        rows.append(dict(pin=label,power_W_m=pin['power_W_m'],surface_T_K=pin['surface_T_K'],
                         final_burnup=pin['burnup_end'],duration_EFPD=pin['end_time_s']/86400,
                         center_c=source['center_c'],minimum_c=source[keys[0]],minimum_radius_um=source[keys[1]],
                         center_T_C=source[keys[2]],gamma_edge_um=source['gamma_edge_um'],
                         alpha_beta_edge_um=source['alpha_beta_edge_um']))
    write_rows(ROOT/'results/two_pin_comparison.csv',rows)
    old_path = ROOT.parent/'step1_8_dp81/results/final_profile.csv'
    old_profile = read(old_path)
    np.savetxt(ROOT/'results/dp81_final_profile.csv',np.column_stack([old_profile[k] for k in old_profile.dtype.names]),
               delimiter=',',header=','.join(old_profile.dtype.names),comments='')
    (ROOT/'results/two_pin_provenance.json').write_text(json.dumps({str(p.relative_to(ROOT.parents[3])):hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (old_path,ROOT.parent/'step1_8_dp81/results/summary.json')},indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--studies',action='store_true',help='Also analyze all DP-81 studies and prior baseline/paired refinement')
    parser.add_argument('--case',choices=CASES,help='Analyze just one named case')
    args = parser.parse_args()
    if args.case:
        analyze_case(args.case)
        return
    analyze_case('dp11');pin_comparison()
    if args.studies:
        study_comparison()


if __name__ == '__main__':
    main()
