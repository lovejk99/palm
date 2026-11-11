"""Draw Step1_6 figures from saved reference and numerical-analysis tables."""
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


def case_figure(output='results'):
    directory=ROOT/output
    profile=read(directory/'final_profile.csv')
    flux=read(directory/'flux_profile.csv')
    previous=read(directory/'step1_5_comparison.csv')
    ref=ROOT/'reference'
    zr=read(ref/'fig3_zr.csv')
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True)
    ax=axes[0,0]
    ax.plot(zr['r_um'],zr['c_Zr'],'k--',label='Hirschhorn Fig. 3 prediction')
    ax.plot(previous['r_um'],previous['step1_5_c'],color='0.55',label='Step1_5: no thermal flux')
    ax.plot(profile['r_um'],profile['c'],color='tab:red',label='Step1_6: prescribed T + thermal flux')
    ax.axhline(.22,color='0.75',lw=.8,ls=':')
    ax.set(ylabel='Zr atom fraction',title='Composition after 284 EFPD')
    ax.legend(fontsize=8)
    ax=axes[0,1]
    for name,field,color in [('alpha','eta_alpha','tab:blue'),('beta','eta_beta','tab:green'),('gamma','phi','tab:purple')]:
        source=read(ref/f'fig3_{name}.csv')
        ax.plot(source['r_um'],source['fraction'],'--',color=color,alpha=.65)
        ax.plot(profile['r_um'],profile[field],color=color,label=name)
    ax.set(ylabel='Phase field / fraction',title='Solid: Step1_6; dashed: full-model Fig. 3')
    ax.legend(ncol=3,fontsize=8)
    ax=axes[1,0]
    temp=read(ref/'fig3_temperature_pixels.csv')
    ax.plot(temp['r_um'],temp['T_C'],'.',color='0.6',ms=2,label='Source pixels')
    ax.plot(profile['r_um'],profile['T_K']-273.15,color='tab:red',label='Prescribed reconstruction')
    ax.set(xlabel='Radius (µm)',ylabel='Temperature (°C)',title='Held fixed throughout the calculation')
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


def control_figure():
    directory=ROOT/'results/zero_thermal'
    p=read(directory/'step1_5_comparison.csv')
    fig,axes=plt.subplots(1,2,figsize=(10,3.8))
    axes[0].plot(p['r_um'],p['step1_5_c'],label='Step1_5')
    axes[0].plot(p['r_um'],p['step1_6_c'],'--',label='Step1_6 with thermal_scale=0')
    axes[0].set(ylabel='Zr atom fraction')
    axes[1].plot(p['r_um'],p['delta_c'],label='c difference')
    axes[1].plot(p['r_um'],p['delta_phi'],label='phi difference')
    axes[1].set(ylabel='Difference from Step1_5')
    for ax in axes:
        ax.set(xlabel='Radius (µm)',xlim=(0,2170))
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
    fig.tight_layout()
    for ext in ('png','pdf'):
        fig.savefig(directory/f'control_comparison.{ext}',dpi=180)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-only',action='store_true')
    parser.add_argument('--zero-thermal',action='store_true')
    parser.add_argument('--refine',action='store_true')
    args=parser.parse_args()
    reference_figure()
    if args.reference_only:
        return
    case_figure()
    if args.zero_thermal:
        control_figure()
    if args.refine:
        case_figure('results/refinement')
    print('Figures written from saved tables.')


if __name__=='__main__':
    main()
