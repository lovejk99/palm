"""Extract the imposed T and comparison phase curves from Hirschhorn Fig. 3.

Source: doc/paper_Hirschhorn_2019, PDF page 6 / journal p. 148.
The embedded raster is extracted without rescaling. No model output is used.
"""
import base64
import csv
import json
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / '.cache'))
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def write_csv(path, header, values):
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(values)


def main():
    ref = ROOT / 'reference'
    ref.mkdir(exist_ok=True)
    svg = ref / 'hirschhorn_fig3_page.svg'
    subprocess.run(['pdftocairo', '-f', '6', '-l', '6', '-svg',
                    str(ROOT.parents[3] / 'doc/paper_Hirschhorn_2019'), str(svg)], check=True)
    images = [e for e in ET.parse(svg).getroot().iter()
              if e.tag.endswith('image') and e.get('width') == '1033']
    if len(images) != 1:
        raise RuntimeError('Expected the original 1033 x 762 Fig. 3 raster')
    href = images[0].get('{http://www.w3.org/1999/xlink}href')
    source = ref / 'hirschhorn_fig3.png'
    source.write_bytes(base64.b64decode(href.split(',', 1)[1]))
    rgb = np.asarray(Image.open(source).convert('RGB')).astype(float)
    assert rgb.shape == (762, 1033, 3)
    # Tick centers measured on the original raster; coordinates are (column,row).
    x_pixels = [141, 316.5, 493, 668.5, 844.5]
    x_fit = np.polyfit(x_pixels, [0, 500, 1000, 1500, 2000], 1)
    phase_y = [15.5, 124, 232, 340.5, 448.5, 556]
    phase_fit = np.polyfit(phase_y, [1, .8, .6, .4, .2, 0], 1)
    temperature_y = [76, 202.5, 329, 455.5]
    temperature_fit = np.polyfit(temperature_y, [700, 680, 660, 640], 1)
    r, g, b = rgb[:, :, 0], rgb[:, :, 1], rgb[:, :, 2]
    masks = dict(alpha=(b > r+15) & (b > g+5),
                 beta=(g > r+12) & (g > b+12),
                 gamma=(r > g+12) & (b > g+12))
    curves = {}
    fig, ax = plt.subplots(figsize=(11, 7))
    ax.imshow(rgb.astype(np.uint8))
    for name, mask in masks.items():
        pixels = []
        for x in range(143, 903):
            selected = np.flatnonzero(mask[12:559, x])+12
            if selected.size:
                pixels.append((x, float(np.median(selected))))
        pixels = np.asarray(pixels)
        values = np.column_stack((np.polyval(x_fit, pixels[:, 0]),
                                  np.polyval(phase_fit, pixels[:, 1]), pixels))
        write_csv(ref / f'fig3_{name}.csv', ['r_um', 'fraction', 'pixel_x', 'pixel_y'], values)
        curves[name] = values
        ax.plot(*pixels.T, '.', ms=1.2, label=name)
    # Grey dashes: reject colored curves and black data. A broad guide corridor
    # identifies this curve; its ordinates come only from actual grey pixels.
    grey = (rgb.max(2)-rgb.min(2) < 3) & (rgb.mean(2) > 165) & (rgb.mean(2) < 230)
    # Black experimental stars have grey antialiased edges. Reject grey pixels
    # within three pixels of dark ink, and interpolate across those occlusions.
    dark = rgb.min(2) < 120
    padded = np.pad(dark, 3, constant_values=True)
    near_dark = np.zeros_like(dark)
    for dy in range(7):
        for dx in range(7):
            near_dark |= padded[dy:dy+dark.shape[0], dx:dx+dark.shape[1]]
    grey &= ~near_dark
    temp_pixels = []
    for x in range(143, 904):
        guide_y = 35+500*((x-141)/763)**2
        lo, hi = max(12, int(guide_y-16)), min(550, int(guide_y+17))
        selected = np.flatnonzero(grey[lo:hi, x])+lo
        if selected.size:
            temp_pixels.append((x, float(np.median(selected))))
    temp_pixels = np.asarray(temp_pixels)
    temp_raw = np.column_stack((np.polyval(x_fit, temp_pixels[:, 0]),
                               np.polyval(temperature_fit, temp_pixels[:, 1]), temp_pixels))
    assert len(temp_raw) > 350
    write_csv(ref / 'fig3_temperature_pixels.csv',
              ['r_um', 'T_C', 'pixel_x', 'pixel_y'], temp_raw)
    # Smooth raster noise before taking spatial chemical-potential gradients.
    # Fit the original grey pixels only, with center symmetry and T(R)=627 C.
    # The quartic is the lowest even polynomial allowing nonparabolic curvature.
    scaled_r = temp_raw[:, 0]/2170
    design = np.column_stack((1-scaled_r**2, 1-scaled_r**4))
    coefficients = np.linalg.lstsq(design, temp_raw[:, 1]-627, rcond=None)[0]
    error = 627+design@coefficients-temp_raw[:, 1]
    smoothing = dict(formula='T_K=900.15+a*(1-(r/R)^2)+b*(1-(r/R)^4)',
                     R_m=.002170, a_K=float(coefficients[0]), b_K=float(coefficients[1]),
                     maximum_pixel_residual_K=float(np.max(np.abs(error))),
                     rms_pixel_residual_K=float(np.sqrt(np.mean(error**2))),
                     reconstruction_tolerance_K=1.0,
                     purpose='Smooth prescribed data; no simulation output or kinetic fit is used.')
    assert smoothing['maximum_pixel_residual_K'] < smoothing['reconstruction_tolerance_K']
    (ref / 'temperature_smoothing.json').write_text(json.dumps(smoothing, indent=2)+'\n')
    radii = np.r_[np.arange(0, 2151, 25), 2170.0]
    s = radii/2170
    temp = 627+coefficients[0]*(1-s*s)+coefficients[1]*(1-s**4)
    assert np.all(np.diff(temp) < 0)
    write_csv(ref / 'temperature.csv', ['r_m', 'T_K'], zip(radii*1e-6, temp+273.15))
    ax.plot(*temp_pixels.T, '.', ms=1.2, label='temperature pixels')
    ax.set(xlim=(130, 915), ylim=(565, 5))
    ax.legend(loc='upper right')
    fig.tight_layout()
    fig.savefig(ref / 'digitization_overlay.png', dpi=180)
    plt.close(fig)
    gamma = curves['gamma']
    hit = np.flatnonzero((gamma[:-1, 1] >= .75) & (gamma[1:, 1] < .75))
    assert len(hit) == 1
    i = hit[0]
    gamma_edge = np.interp(.75, gamma[i:i+2, 1][::-1], gamma[i:i+2, 0][::-1])
    # Phase crossover independent of the imposed temperature: alpha = beta.
    grid = np.arange(1500, 1801, 1)
    delta = np.interp(grid, curves['alpha'][:, 0], curves['alpha'][:, 1])-np.interp(
        grid, curves['beta'][:, 0], curves['beta'][:, 1])
    ab_edge = np.interp(0, delta, grid)
    targets = [('gamma_edge_phi_0.75', gamma_edge, 60, 'um'),
               ('alpha_beta_equal', ab_edge, 60, 'um'),
               ('phi_at_1250_um', np.interp(1250, gamma[:, 0], gamma[:, 1]), .05, '1'),
               ('phi_at_1900_um', np.interp(1900, gamma[:, 0], gamma[:, 1]), .05, '1')]
    write_csv(ref / 'phase_targets.csv', ['quantity', 'paper', 'tolerance', 'unit'], targets)
    report = dict(source='Hirschhorn 2019 Fig. 3, journal p. 148 / PDF page 6',
                  raster_size=[1033, 762], radial_tick_pixels=x_pixels,
                  phase_tick_pixels=phase_y, temperature_tick_pixels=temperature_y,
                  x_fit=x_fit.tolist(), phase_fit=phase_fit.tolist(),
                  temperature_fit=temperature_fit.tolist(),
                  temperature_reading_uncertainty_K=.5, position_reading_uncertainty_um=5,
                  fraction_reading_uncertainty=.01, temperature_pixels=len(temp_raw),
                  prescribed_center_K=float(temp[0]+273.15), prescribed_surface_K=900.15,
                  temperature_adjustments='Even quartic reconstruction; T(R)=627 C; see temperature_smoothing.json',
                  comparison_type='published full-model predictions, not experimental phase data')
    (ref / 'digitization.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))
    print(targets)


if __name__ == '__main__':
    main()
