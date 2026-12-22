"""Draw source overlays and figures from saved reference/analysis tables only."""
import argparse
import json
import os
from config import ROOT,directory
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'.cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    return np.atleast_1d(np.genfromtxt(path,delimiter=',',names=True))


def save(fig,path):
    fig.tight_layout()
    fig.savefig(path.with_suffix('.png'),dpi=180,bbox_inches='tight')
    fig.savefig(path.with_suffix('.pdf'),bbox_inches='tight')
    plt.close(fig)


def reference_figure():
    ref = ROOT/'reference'
    fig,ax = plt.subplots(figsize=(13,9))
    ax.imshow(plt.imread(ref/'hirschhorn_fig5.png'))
    for name,color in [('zr','red'),('alpha','blue'),('beta','green'),('gamma','purple'),('temperature','orange')]:
        p = read(ref/f'fig5_{name}.csv')
        ax.scatter(p['pixel_x'],p['pixel_y'],s=4,c=color,label=name)
    p = read(ref/'fig5_pie.csv')
    ax.scatter(p['pixel_x'],p['pixel_y'],s=40,facecolors='none',edgecolors='cyan',label='resolved PIE stars')
    ax.set(xlim=(120,920),ylim=(580,0),xlabel='Source pixel x',ylabel='Source pixel y',
           title='Fig. 5 extraction: coordinates measured from source pixels')
    ax.legend(loc='upper left',bbox_to_anchor=(1,1),fontsize=9)
    save(fig,ref/'fig5_digitization_overlay')


def comparison_figure():
    out,ref = ROOT/'results',ROOT/'reference'
    p = read(out/'final_profile.csv');r = p['r_um']
    fig,axs = plt.subplots(2,2,figsize=(13,9))
    ax = axs[0,0]
    source = read(ref/'fig5_zr.csv');pie = read(ref/'fig5_pie.csv')
    ax.scatter(pie['r_um'],pie['c_Zr'],c='.35',marker='*',s=15,label='Resolved DP-11 PIE stars')
    ax.plot(source['r_um'],source['c_Zr'],'k--',label='Hirschhorn Fig. 5 prediction')
    ax.plot(r,p['c'],'r-',label='Step1_9 calculation')
    ax.set(ylabel='Zr atom fraction',title='DP-11 at 7.7 at.% burnup; assumed 583.147 EFPD')
    ax.legend(fontsize=8)
    ax = axs[0,1]
    for name,field,color in [('alpha','eta_alpha','tab:blue'),('beta','eta_beta','tab:green'),('gamma','phi','tab:purple')]:
        source = read(ref/f'fig5_{name}.csv')
        ax.plot(r,p[field],color=color,label=name)
        ax.plot(source['r_um'],source['fraction'],'--',color=color,alpha=.6)
    ax.set(ylabel='Phase field / fraction',title='Solid: calculation; dashed: Fig. 5')
    ax.legend()
    ax = axs[1,0]
    source = read(ref/'fig5_temperature.csv')
    ax.plot(source['r_um'],source['T_C'],'k--',label='Fig. 5 pixels')
    ax.plot(r,p['T_K']-273.15,'r-',label='Calculated heat balance')
    ax.set(ylabel='Temperature (°C)',title='Final temperature');ax.legend()
    ax = axs[1,1];flux = read(out/'final_flux.csv')
    for name,color in [('chemical','tab:blue'),('thermal','red'),('total','black')]:
        ax.plot(flux['r_um'],flux[f'J_{name}_m_s']*1e12,color=color,label=name)
    ax.axhline(0,color='.7',lw=.7)
    ax.set(ylabel='Flux ($10^{-12}$ m/s)',title='Final FE Gauss-point flux; positive outward');ax.legend()
    for ax in axs.flat:
        ax.set(xlabel='Radius (µm)',xlim=(0,2170));ax.grid(alpha=.2)
    save(fig,out/'comparison')


def thermal_figures():
    out = ROOT/'results';history = read(out/'thermal_history.csv')
    profiles = read(out/'burnup_profiles.csv');centers = read(out/'burnup_centers.csv')
    fig,axs = plt.subplots(2,2,figsize=(12,8))
    for ax,field,label in zip(axs.flat,('T_K','c','k_W_m_K','qdot_W_m3'),
                              ('Temperature (°C)','Zr atom fraction','Conductivity (W/m/K)','Heat source ($10^9$ W/m³)')):
        for b in np.unique(profiles['burnup']):
            part = profiles[profiles['burnup']==b]
            values = part[field]-(273.15 if field=='T_K' else 0)
            if field=='qdot_W_m3':values = values/1e9
            ax.plot(part['r_um'],values,label=f'{b*100:g} at.%')
        ax.set(xlabel='Radius (µm)',ylabel=label,xlim=(0,2170));ax.grid(alpha=.2)
    axs[0,0].legend();fig.suptitle('DP-11 evolution at saved burnup checkpoints')
    save(fig,out/'evolution_profiles')
    fig,axs = plt.subplots(2,2,figsize=(12,8));b = history['burnup']*100
    axs[0,0].plot(b,history['center_T_C'],label='Coupled center')
    axs[0,0].plot(centers['burnup']*100,centers['frozen_center_T_C'],'o--',label='Frozen uniform-composition heat solution')
    axs[0,0].set(ylabel='Center temperature (°C)');axs[0,0].legend(fontsize=8)
    axs[0,1].plot(b,history['center_c']);axs[0,1].set(ylabel='Center Zr atom fraction')
    axs[1,0].plot(b,history['k_c']);axs[1,0].set(ylabel='Conductivity multiplier')
    axs[1,1].plot(b,history['linear_power_W_m']/1000,label='Integrated source')
    axs[1,1].plot(b,history['rounded_fit_power_W_m']/1000,'--',label='Printed source identity')
    axs[1,1].set(ylabel='Linear power (kW/m)');axs[1,1].legend()
    for ax in axs.flat:
        ax.set(xlabel='Burnup (at.%)');ax.grid(alpha=.2)
    fig.suptitle('DP-11 history; no source-history data claimed for Fig. 5')
    save(fig,out/'thermal_history')


def two_pin_figure():
    out = ROOT/'results'
    fig,axs = plt.subplots(1,3,figsize=(15,4))
    for name,path in [('DP-81: 3.6 at.%',out/'dp81_final_profile.csv'),('DP-11: 7.7 at.%',out/'final_profile.csv')]:
        p = read(path)
        for ax,field,label in zip(axs,('c','phi','T_K'),('Zr atom fraction','Gamma phase field','Temperature (°C)')):
            ax.plot(p['r_um'],p[field]-(273.15 if field=='T_K' else 0),label=name)
            ax.set(xlabel='Radius (µm)',ylabel=label,xlim=(0,2170));ax.grid(alpha=.2)
    axs[0].legend();fig.suptitle('Same material model; different pin operating conditions and assumed durations')
    save(fig,out/'two_pin_comparison')


def study_figures():
    out = ROOT/'results/dp81_studies'
    base = read(directory('baseline')/'final_profile.csv')
    sequences = [('Mesh study',('mesh_500','baseline','mesh_2000'),('500 elements','1000 elements','2000 elements')),
                 ('Time-cap study',('baseline','time_half','time_quarter'),('100000 s','50000 s','25000 s'))]
    fig,axs = plt.subplots(2,2,figsize=(13,8))
    for col,(title,names,labels) in enumerate(sequences):
        for name,label in zip(names,labels):
            p = read(directory(name)/'final_profile.csv')
            axs[0,col].plot(p['r_um'],p['c'],label=label)
            grid = np.unique(np.r_[p['r_um'],base['r_um']])
            delta = np.interp(grid,p['r_um'],p['c'])-np.interp(grid,base['r_um'],base['c'])
            axs[1,col].plot(grid,delta,label=label)
        axs[0,col].set(title=title,ylabel='Final Zr atom fraction');axs[0,col].legend()
        axs[1,col].set(ylabel='Zr difference from baseline')
    for ax in axs.flat:
        ax.set(xlabel='Radius (µm)',xlim=(0,2170));ax.grid(alpha=.2)
    fig.suptitle('DP-81 independent studies: initial step fixed at 10 s; no fitted parameters')
    save(fig,out/'independent_studies')
    fig,axs = plt.subplots(2,2,figsize=(13,8))
    for col,(title,names,labels) in enumerate(sequences):
        for name,label in zip(names,labels):
            p = read(directory(name)/'final_profile.csv');grid = np.unique(np.r_[p['r_um'],base['r_um']])
            for row,field in enumerate(('phi','T_K')):
                delta = np.interp(grid,p['r_um'],p[field])-np.interp(grid,base['r_um'],base[field])
                axs[row,col].plot(grid,delta,label=label)
        axs[0,col].set(title=title,ylabel='Gamma phase-field difference');axs[0,col].legend()
        axs[1,col].set(ylabel='Temperature difference (K)')
    for ax in axs.flat:
        ax.set(xlabel='Radius (µm)',xlim=(0,2170));ax.grid(alpha=.2)
    save(fig,out/'phase_temperature_differences')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-only',action='store_true')
    parser.add_argument('--studies',action='store_true')
    args = parser.parse_args()
    reference_figure()
    if args.reference_only:return
    comparison_figure();thermal_figures();two_pin_figure()
    if args.studies:study_figures()


if __name__ == '__main__':
    main()
