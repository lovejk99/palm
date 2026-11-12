"""Draw Step1_8 figures from saved reference and numerical-analysis tables."""
import argparse
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'.cache'))
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read(path):
    return np.atleast_1d(np.genfromtxt(path,delimiter=',',names=True))


def reference_figure():
    ref=ROOT/'reference';rgb=np.asarray(Image.open(ref/'hirschhorn_fig4.png'))
    fig,axes=plt.subplots(2,1,figsize=(11,11))
    for ax in axes:
        ax.imshow(rgb);ax.set_xlim(130,915);ax.set_ylim(565,5)
    for name,field,color in [('zr','c_Zr','red'),('temperature','T_C','orange'),('alpha','fraction','tab:blue'),('beta','fraction','tab:green'),('gamma','fraction','tab:purple')]:
        d=read(ref/f'fig4_{name}.csv');axes[0].plot(d['pixel_x'],d['pixel_y'],'.',ms=1.6,color=color,label=name)
    p=read(ref/'fig4_pie.csv');axes[1].plot(p['pixel_x'],p['pixel_y'],'o',ms=5,mfc='none',mec='red',label=f'{len(p)} resolved star centers')
    axes[0].set_title('Fig. 4 model curves: retained source pixels');axes[0].legend(ncol=5)
    axes[1].set_title('Fig. 4 PIE subset: detected source star centers');axes[1].legend()
    fig.tight_layout();fig.savefig(ref/'fig4_digitization_overlay.png',dpi=180);plt.close(fig)
    for name in ['fig6','fig7']:
        fig,ax=plt.subplots(figsize=(12,10));ax.imshow(Image.open(ref/f'hirschhorn_{name}.png').convert('RGB'))
        for label in 'abcd':
            d=read(ref/(f'fig6_{label}_temperature.csv' if name=='fig6' else f'fig7_{label}.csv'))
            ax.plot(d['pixel_x'],d['pixel_y'],'.',ms=1.3,color='red')
            if name=='fig6':
                d=read(ref/f'fig6_{label}_center_zr_pixels.csv');ax.plot(d['pixel_x'],d['pixel_y'],'.',ms=2,color='blue')
        ax.set_title(f'{name}: retained source pixels');ax.set_axis_off();fig.tight_layout()
        fig.savefig(ref/f'{name}_digitization_overlay.png',dpi=180);plt.close(fig)


def case_figure(output='results'):
    directory=ROOT/output
    case_label='Step1_8: chemical-only gamma scaling' if 'chemical_only' in output else 'Step1_8: shared gamma scaling'
    profile=read(directory/'final_profile.csv')
    flux=read(directory/'flux_profile.csv')
    previous=read(directory/'step1_7_comparison.csv')
    ref=ROOT/'reference'
    zr=read(ref/'fig4_zr.csv')
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True)
    ax=axes[0,0]
    ax.plot(zr['r_um'],zr['c_Zr'],'k--',label='Hirschhorn Fig. 4 prediction')
    ax.plot(previous['r_um'],previous['step1_7_c'],color='0.55',label='Step1_7: unit modifiers')
    ax.plot(profile['r_um'],profile['c'],color='tab:red',label=case_label)
    pie=read(ref/'fig4_pie.csv')
    ax.plot(pie['r_um'],pie['c_Zr'],'k*',ms=3,alpha=.55,label='Resolved PIE stars')
    ax.axhline(.22,color='0.75',lw=.8,ls=':')
    ax.set(ylabel='Zr atom fraction',title='Composition after 284 EFPD')
    ax.legend(fontsize=8)
    ax=axes[0,1]
    for name,field,color in [('alpha','eta_alpha','tab:blue'),('beta','eta_beta','tab:green'),('gamma','phi','tab:purple')]:
        source=read(ref/f'fig4_{name}.csv')
        ax.plot(source['r_um'],source['fraction'],'--',color=color,alpha=.65)
        ax.plot(profile['r_um'],profile[field],color=color,label=name)
    ax.set(ylabel='Phase field / fraction',title='Solid: Step1_8; dashed: full-model Fig. 4')
    ax.legend(ncol=3,fontsize=8)
    ax=axes[1,0]
    temp=read(ref/'fig4_temperature.csv')
    ax.plot(temp['r_um'],temp['T_C'],'.',color='0.6',ms=2,label='Source pixels')
    ax.plot(profile['r_um'],profile['T_K']-273.15,color='tab:red',label='Coupled heat solution')
    ax.set(xlabel='Radius (µm)',ylabel='Temperature (°C)',title='End-of-life temperature')
    ax.legend(fontsize=8)
    ax=axes[1,1]
    for key,label,color in [('J_chemical_m_s','Chemical','tab:blue'),('J_thermal_m_s','Thermal','tab:red'),('J_total_m_s','Total','black')]:
        ax.plot(flux['r_um'],flux[key]*1e12,label=label,color=color,lw=1)
    ax.axhline(0,color='0.6',lw=.7)
    ax.set(xlabel='Radius (µm)',ylabel='Flux (10⁻¹² m/s)',title='Final FE Gauss-point flux; positive = outward')
    ax.legend(fontsize=8)
    for ax in axes.flat:
        ax.set_xlim(0,2170)
        ax.grid(alpha=.2)
    fig.tight_layout()
    for ext in ('png','pdf'):
        fig.savefig(directory/f'comparison.{ext}',dpi=180)
    plt.close(fig)


def save(fig,path):
    fig.tight_layout()
    for ext in ('png','pdf'):
        fig.savefig(f'{path}.{ext}',dpi=180)
    plt.close(fig)


def thermal_figures(output='results'):
    directory=ROOT/output
    profiles=read(directory/'burnup_profiles.csv')
    history=read(directory/'thermal_history.csv')
    centers=read(directory/'burnup_comparison.csv')
    fig,axes=plt.subplots(2,2,figsize=(11,8),sharex=True,sharey=True)
    for i,(ax,b) in enumerate(zip(axes.flat,centers['burnup'])):
        p=profiles[np.isclose(profiles['burnup'],b)]
        source=read(ROOT/f'reference/fig6_{"abcd"[i]}_temperature.csv')
        ax.plot(p['r_um'],p['T_K']-273.15,color='tab:red',label='Step1_8: shared gamma scaling')
        ax.plot(source['r_um'],source['T_C'],'--',color='0.35',label='Fig. 6: optimized source')
        ax.set(title=f'Burnup = {b*100:g} at.%',xlim=(0,2170),ylim=(620,750))
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    for ax in axes[:,0]: ax.set_ylabel('Temperature (°C)')
    for ax in axes[1]: ax.set_xlabel('Radius (µm)')
    save(fig,directory/'temperature_profiles')
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    axes[0,0].plot(history['burnup']*100,history['center_T_C'],label='Step1_8 coupled')
    axes[0,0].plot(centers['burnup']*100,centers['source_Fig6_center_C'],'o',label='Fig. 6 source readings')
    axes[0,0].plot(centers['burnup']*100,centers['frozen_center_C'],'x',label='Independent frozen c = 0.22')
    axes[0,0].set(ylabel='Center temperature (°C)',title='Thermal history')
    axes[0,0].legend(fontsize=8)
    axes[0,1].plot(history['burnup']*100,history['k_c'])
    axes[0,1].set(ylabel='Conductivity multiplier',title='Prescribed burnup correction')
    axes[1,0].plot(history['burnup']*100,history['linear_power_W_m']/1000,label='Integrated MOOSE source')
    axes[1,0].plot(history['burnup']*100,history['rounded_fit_power_W_m']/1000,'--',label='Conserved-composition identity')
    axes[1,0].set(ylabel='Linear power (kW/m)',title='Composition-dependent source')
    axes[1,0].legend(fontsize=8)
    axes[1,1].plot(history['burnup']*100,history['center_c'])
    source_c=read(directory/'center_composition_comparison.csv')
    axes[1,1].plot(source_c['burnup']*100,source_c['source_c'],'o',label='Fig. 6 source readings')
    axes[1,1].set(ylabel='Center Zr atom fraction',title='Coupled redistribution')
    axes[1,1].legend(fontsize=8)
    for ax in axes.flat:
        ax.set(xlabel='Burnup (at.%)',xlim=(0,3.6));ax.grid(alpha=.2)
        for b in (.75,1.5): ax.axvline(b,color='0.7',lw=.7,ls=':')
    save(fig,directory/'thermal_history')
    fig,axes=plt.subplots(1,3,figsize=(13,4))
    for i,b in enumerate(centers['burnup']):
        p=profiles[np.isclose(profiles['burnup'],b)]
        label=f'{b*100:g} at.%'
        for ax,key in zip(axes,['c','k_W_m_K','qdot_W_m3']):
            ax.plot(p['r_um'],p[key]/(1e9 if key=='qdot_W_m3' else 1),label=label)
    for ax,y in zip(axes,['Zr atom fraction','Conductivity (W/(m K))','Heat source (GW/m³)']):
        ax.set(xlabel='Radius (µm)',ylabel=y,xlim=(0,2170));ax.grid(alpha=.2)
    axes[0].legend(fontsize=8)
    save(fig,directory/'coupling_profiles')


def refinement_figure():
    a=read(ROOT/'results/final_profile.csv');b=read(ROOT/'results/refinement/final_profile.csv')
    fig,axes=plt.subplots(1,3,figsize=(13,4))
    for ax,key,ylabel in zip(axes,['c','phi','T_K'],['Zr atom fraction','Gamma field','Temperature (K)']):
        ax.plot(a['r_um'],a[key],label='1000 elements; dtmax 100000 s')
        ax.plot(b['r_um'],b[key],'--',label='2000 elements; dtmax 50000 s')
        ax.set(xlabel='Radius (µm)',ylabel=ylabel,xlim=(0,2170));ax.grid(alpha=.2)
    axes[0].legend(fontsize=8)
    save(fig,ROOT/'results/refinement_comparison')


def effective_figure(output='results'):
    directory=ROOT/output;p=read(directory/'effective_gamma_profile.csv');h=read(directory/'effective_gamma_history.csv')
    fig,axes=plt.subplots(2,2,figsize=(12,8.5))
    for ax,label,key,model in [(axes[0,0],'a','D_m2_s','D_gamma_m2_s'),(axes[0,1],'b','Q_kJ_mol','Q_gamma_kJ_mol')]:
        source=read(ROOT/f'reference/fig7_{label}.csv')
        ax.plot(source['r_um'],source[key],'k--',label='Hirschhorn Fig. 7')
        ax.plot(p['r_um'],p[model],label='Step1_8')
        ax.set(xlabel='Radius (µm)',xlim=(0,2170))
    axes[0,0].set(yscale='log',ylabel='Effective gamma diffusivity (m²/s)',title='(a) Final radial profile')
    axes[0,1].set(ylabel='Effective gamma heat of transport (kJ/mol)',title='(b) Final radial profile')
    for ax,label,key,dr,rz in [(axes[1,0],'c','D_m2_s','D_dr_m2_s','D_RZ_m2_s'),(axes[1,1],'d','Q_kJ_mol','Q_dr_kJ_mol','Q_RZ_kJ_mol')]:
        source=read(ROOT/f'reference/fig7_{label}.csv')
        ax.plot(source['burnup_at_percent'],source[key],'k--',label='Hirschhorn radial average')
        ax.plot(h['burnup_at_percent'],h[dr],label='Step1_8: average over radius')
        ax.plot(h['burnup_at_percent'],h[rz],label='Step1_8: RZ average')
        ax.set(xlabel='Burnup (at.%)',xlim=(0,3.6))
        for b in (.75,1.5): ax.axvline(b,color='0.7',ls=':',lw=.8)
    axes[1,0].set(ylabel='Average effective diffusivity (m²/s)',title='(c) Time evolution')
    axes[1,1].set(ylabel='Average heat of transport (kJ/mol)',title='(d) Time evolution')
    for ax in axes.flat: ax.grid(alpha=.2);ax.legend(fontsize=8)
    if 'chemical_only' in output: fig.suptitle('Chemical-only gamma modifier interpretation')
    save(fig,directory/'effective_gamma_comparison')


def interpretation_figure():
    fig,axes=plt.subplots(1,3,figsize=(14,4))
    for folder,label in [('results','Shared gamma scaling'),('results/chemical_only','Chemical-only gamma scaling')]:
        d=ROOT/folder;p=read(d/'final_profile.csv');k=read(d/'effective_gamma_profile.csv')
        axes[0].plot(p['r_um'],p['c'],label=label)
        axes[1].plot(p['r_um'],p['T_K']-273.15,label=label)
        axes[2].plot(k['r_um'],k['Q_gamma_kJ_mol'],label=label)
    for ax,path,x,y in [(axes[0],'fig4_zr.csv','r_um','c_Zr'),(axes[1],'fig4_temperature.csv','r_um','T_C'),(axes[2],'fig7_b.csv','r_um','Q_kJ_mol')]:
        source=read(ROOT/'reference'/path);ax.plot(source[x],source[y],'k--',label='Published source')
        ax.set(xlabel='Radius (µm)',xlim=(0,2170));ax.grid(alpha=.2)
    axes[0].set(ylabel='Zr atom fraction');axes[1].set(ylabel='Temperature (°C)');axes[2].set(ylabel='Effective gamma heat (kJ/mol)')
    axes[0].legend(fontsize=8)
    save(fig,ROOT/'results/gamma_interpretation_comparison')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-only',action='store_true')
    parser.add_argument('--refine',action='store_true')
    parser.add_argument('--literal',action='store_true')
    args=parser.parse_args()
    reference_figure()
    if args.reference_only:
        return
    case_figure()
    thermal_figures()
    effective_figure()
    if args.refine:
        case_figure('results/refinement')
        thermal_figures('results/refinement')
        refinement_figure()
    if args.literal:
        case_figure('results/chemical_only')
        effective_figure('results/chemical_only')
        interpretation_figure()
    print('Figures written from saved tables.')


if __name__=='__main__':
    main()
