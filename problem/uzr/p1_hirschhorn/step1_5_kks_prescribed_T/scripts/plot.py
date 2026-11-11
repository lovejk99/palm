"""Plot completed Step 1.5 analysis and the stored source-extraction coordinates."""
import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(path):
    with path.open() as handle:
        return np.atleast_1d(np.genfromtxt((line for line in handle if not line.startswith("#")),
                                         delimiter=",", names=True))


def plot_reference():
    ref = ROOT/'reference'
    rgb = np.asarray(Image.open(ref/'hirschhorn_fig3.png'))
    fig, ax = plt.subplots(figsize=(11, 7))
    ax.imshow(rgb)
    for name in ['alpha', 'beta', 'gamma']:
        data = read(ref/f'fig3_{name}.csv')
        ax.plot(data['pixel_x'], data['pixel_y'], '.', ms=1.2, label=name)
    temperature = read(ref/'fig3_temperature_pixels.csv')
    ax.plot(temperature['pixel_x'], temperature['pixel_y'], '.', ms=1.2, label='temperature pixels')
    ax.set(xlim=(130, 915), ylim=(565, 5))
    ax.legend(loc='upper right')
    fig.tight_layout()
    fig.savefig(ref/'digitization_overlay.png', dpi=180)
    plt.close(fig)


def main(output='results'):
    directory = ROOT/output
    data = read(directory/'final_profile.csv')
    initial = read(directory/'initial_conditions.csv')
    report = json.loads((directory/'summary.json').read_text())
    r, t, c, phi = data['r_um'], data['T_K'], data['c'], data['phi']
    alpha, beta, phi_eq = data['eta_alpha'], data['eta_beta'], data['phi_equilibrium']
    gamma_edge, ab_edge = report['gamma_edge_um'], report['alpha_beta_edge_um']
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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-only', action='store_true', help='Plot only source extraction')
    parser.add_argument('--refine', action='store_true', help='Also plot completed refinement analysis')
    args = parser.parse_args()
    plot_reference()
    if not args.reference_only:
        main()
        if args.refine:
            main(output='results/refinement')
