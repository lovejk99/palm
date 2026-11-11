"""Draw Step1_7 figures from saved reference and numerical-analysis tables."""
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
    ref=ROOT/'reference'
    rgb=np.asarray(Image.open(ref/'hirschhorn_fig3.png'))
    zr=read(ref/'fig3_zr.csv')
    fig,axes=plt.subplots(2,1,figsize=(11,9),height_ratios=[2,1])
    for ax in axes:
        ax.imshow(rgb)
        ax.plot(zr['pixel_x'],zr['pixel_y'],'.',ms=2,color='red',label='Retained Zr-curve pixels')
        ax.set_xlim(130,915)
    axes[0].set_ylim(565,5)
    for name in ('alpha','beta','gamma'):
        d=read(ref/f'fig3_{name}.csv')
        axes[0].plot(d['pixel_x'],d['pixel_y'],'.',ms=1,label=name)
    t=read(ref/'fig3_temperature_pixels.csv')
    axes[0].plot(t['pixel_x'],t['pixel_y'],'.',ms=1,color='orange',label='Temperature pixels')
    axes[0].legend(fontsize=8,loc='upper right')
    axes[1].set_ylim(520,395)
    axes[1].set_title('Source Zr prediction: retained pixels; black experimental stars are excluded')
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(ref/'digitization_overlay.png',dpi=180)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(12,10))
    ax.imshow(Image.open(ref/'hirschhorn_fig6.png'))
    for label in 'abcd':
        data=read(ref/f'fig6_{label}_temperature.csv')
        ax.plot(data['pixel_x'],data['pixel_y'],'.',color='tab:red',ms=1.3)
    ax.set_title('Fig. 6: retained temperature pixels (optimized source model)')
    ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(ref/'fig6_digitization_overlay.png',dpi=180)
    plt.close(fig)


def case_figure(output='results'):
    directory=ROOT/output
    profile=read(directory/'final_profile.csv')
    flux=read(directory/'flux_profile.csv')
    previous=read(directory/'step1_6_comparison.csv')
    ref=ROOT/'reference'
    zr=read(ref/'fig3_zr.csv')
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True)
    ax=axes[0,0]
    ax.plot(zr['r_um'],zr['c_Zr'],'k--',label='Hirschhorn Fig. 3 prediction')
    ax.plot(previous['r_um'],previous['step1_6_c'],color='0.55',label='Step1_6: prescribed T')
    ax.plot(profile['r_um'],profile['c'],color='tab:red',label='Step1_7: coupled heat')
    ax.axhline(.22,color='0.75',lw=.8,ls=':')
    ax.set(ylabel='Zr atom fraction',title='Composition after 284 EFPD')
    ax.legend(fontsize=8)
    ax=axes[0,1]
    for name,field,color in [('alpha','eta_alpha','tab:blue'),('beta','eta_beta','tab:green'),('gamma','phi','tab:purple')]:
        source=read(ref/f'fig3_{name}.csv')
        ax.plot(source['r_um'],source['fraction'],'--',color=color,alpha=.65)
        ax.plot(profile['r_um'],profile[field],color=color,label=name)
    ax.set(ylabel='Phase field / fraction',title='Solid: Step1_7; dashed: full-model Fig. 3')
    ax.legend(ncol=3,fontsize=8)
    ax=axes[1,0]
    temp=read(ref/'fig3_temperature_pixels.csv')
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
        ax.plot(p['r_um'],p['T_K']-273.15,color='tab:red',label='Step1_7: unit modifiers')
        ax.plot(source['r_um'],source['T_C'],'--',color='0.35',label='Fig. 6: optimized source')
        ax.set(title=f'Burnup = {b*100:g} at.%',xlim=(0,2170),ylim=(620,750))
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    for ax in axes[:,0]: ax.set_ylabel('Temperature (°C)')
    for ax in axes[1]: ax.set_xlabel('Radius (µm)')
    save(fig,directory/'temperature_profiles')
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    axes[0,0].plot(history['burnup']*100,history['center_T_C'],label='Step1_7 coupled')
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
    axes[1,1].set(ylabel='Center Zr atom fraction',title='Coupled redistribution')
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


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-only',action='store_true')
    parser.add_argument('--refine',action='store_true')
    args=parser.parse_args()
    reference_figure()
    if args.reference_only:
        return
    case_figure()
    thermal_figures()
    if args.refine:
        case_figure('results/refinement')
        thermal_figures('results/refinement')
        refinement_figure()
    print('Figures written from saved tables.')


if __name__=='__main__':
    main()
