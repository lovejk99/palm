"""Extract source curves from Hirschhorn Figs. 3 and 6; no model output is used.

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

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / '.cache'))
import numpy as np
from PIL import Image


def write_csv(path, header, values):
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, lineterminator="\n")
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
                     purpose='Reference-only smoothing retained for Fig. 3 comparison; not a Step1_7 heat input.')
    (ref / 'temperature_smoothing.json').write_text(json.dumps(smoothing, indent=2)+'\n')
    radii = np.r_[np.arange(0, 2151, 25), 2170.0]
    s = radii/2170
    temp = 627+coefficients[0]*(1-s*s)+coefficients[1]*(1-s**4)
    assert np.all(np.diff(temp) < 0)
    write_csv(ref / 'temperature.csv', ['r_m', 'T_K'], zip(radii*1e-6, temp+273.15))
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
    targets = [('gamma_edge_phi_0.75', gamma_edge, 'um'),
               ('alpha_beta_equal', ab_edge, 'um'),
               ('phi_at_1250_um', np.interp(1250, gamma[:, 0], gamma[:, 1]), '1'),
               ('phi_at_1900_um', np.interp(1900, gamma[:, 0], gamma[:, 1]), '1')]
    write_csv(ref / 'phase_targets.csv', ['quantity', 'paper', 'unit'], targets)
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
    extract_zr(rgb, x_fit, phase_fit, ref)
    print(json.dumps(report, indent=2))
    print(targets)
    extract_fig6(ref)



def extract_zr(rgb, x_fit, fraction_fit, ref):
    """Trace the black prediction independently of black PIE stars.

    Guides are manually read pixel coordinates on the SOURCE image. A narrow
    corridor selects real dark pixels, never model output. Star overlaps and
    ambiguous ink are excluded. Wider ink is retained on the steep dip where
    the source curve is visibly separate from the stars.
    """
    guides=np.array([[143,417],[250,418],[350,419],[450,422],[468,421],
                     [472,424],[474,430],[476,442],[478,458],[480,477],
                     [482,492],[484,502],[486,506],[488,503],[490,495],
                     [492,485],[494,475],[496,465],[503,449],[520,445],
                     [560,447],[600,450],[630,455],[640,456],[650,450],
                     [660,441],[680,439],[700,435],[710,428],[720,419],
                     [730,425],[740,431],[750,432],[770,432],[780,434],
                     [800,437],[820,437],[840,437],[880,437],[902,437]],float)
    occlusions=[(495,510),(552,570),(636,655),(693,714),(751,766),
                (796,811),(845,870),(891,902)]
    write_csv(ref/'zr_curve_guides.csv',['pixel_x','pixel_y'],guides)
    dark=(rgb.max(2)<100)
    points=[]
    excluded=[]
    for x in range(143,903):
        if any(lo<=x<=hi for lo,hi in occlusions):
            excluded.append((x,'source_star_occlusion_interval'))
            continue
        guide=float(np.interp(x,guides[:,0],guides[:,1]))
        steep=474<=x<=494
        lo,hi=(410,520) if steep else (max(16,int(guide)-7),min(554,int(guide)+8))
        ys=np.flatnonzero(dark[lo:hi,x])+lo
        if not len(ys):
            excluded.append((x,'no_dark_pixel_in_corridor'))
            continue
        groups=np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)
        selected=min(groups,key=lambda g:abs(np.median(g)-guide))
        # Exclude star/curve overlaps instead of tracing their combined centroid.
        if len(selected)>(40 if steep else 8):
            excluded.append((x,'tall_connected_ink_or_star_overlap'))
            continue
        if selected[0]==lo or selected[-1]==hi-1:
            excluded.append((x,'ink_reaches_corridor_edge'))
            continue
        y=float(np.median(selected))
        if not steep and abs(y-guide)>3:
            excluded.append((x,'ink_inconsistent_with_source_curve_guide'))
            continue
        points.append((float(np.polyval(x_fit,x)),float(np.polyval(fraction_fit,y)),x,y))
    points=np.asarray(points)
    if len(points)<400 or not np.all(np.diff(points[:,0])>0):
        raise RuntimeError('Zr extraction has insufficient coverage or unordered positions')
    write_csv(ref/'fig3_zr.csv',['r_um','c_Zr','pixel_x','pixel_y'],points)
    write_csv(ref/'zr_curve_exclusions.csv',['pixel_x','reason'],excluded)
    report=dict(source='Hirschhorn 2019 Fig. 3 solid black prediction, PDF page 6',
                observable='Zr atom fraction; black star experimental points are excluded',
                dark_rgb_max=100,corridor_half_width_pixels=7,maximum_ink_height_pixels=8,steep_segment_maximum_ink_height_pixels=40,
                star_occlusion_intervals_pixels=occlusions,maximum_guide_deviation_pixels=3,
                retained_columns=len(points),excluded_columns=len(excluded),
                radius_domain_um=[float(points[0,0]),float(points[-1,0])],
                maximum_gap_um=float(np.diff(points[:,0]).max()),
                x_fit=x_fit.tolist(),fraction_fit=fraction_fit.tolist(),
                position_reading_estimate_um=5,fraction_reading_estimate=.01,
                uncertainty_note='Graphical reading estimates, not experimental error bars or acceptance limits.',
                interpolation='Linear only between retained source coordinates; no endpoint extrapolation.',
                guide_origin='Manually read from the original raster; guides only locate source ink.')
    (ref/'zr_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Zr curve:',json.dumps(report,indent=2))


def extract_fig6(ref):
    """Digitize all four grey temperature curves in the optimized Fig. 6."""
    svg=ref/'hirschhorn_fig6_page.svg'
    subprocess.run(['pdftocairo','-f','8','-l','8','-svg',
        str(ROOT.parents[3]/'doc/paper_Hirschhorn_2019'),str(svg)],check=True)
    embedded=[e for e in ET.parse(svg).getroot().iter()
              if e.tag.endswith('image') and e.get('width')=='1777']
    if len(embedded)!=1:
        raise RuntimeError('Expected the original 1777 x 1475 Fig. 6 raster')
    source=ref/'hirschhorn_fig6.png'
    source.write_bytes(base64.b64decode(embedded[0].get(
        '{http://www.w3.org/1999/xlink}href').split(',',1)[1]))
    rgb=np.asarray(Image.open(source).convert('RGB')).astype(float)
    if rgb.shape!=(1475,1777,3):
        raise RuntimeError('Unexpected Fig. 6 image size')
    grey=(rgb.max(2)-rgb.min(2)<3)&(rgb.mean(2)>165)&(rgb.mean(2)<230)
    dark=rgb.min(2)<120
    padded=np.pad(dark,3,constant_values=True)
    near=np.zeros_like(dark)
    for dy in range(7):
        for dx in range(7):
            near|=padded[dy:dy+dark.shape[0],dx:dx+dark.shape[1]]
    grey&=~near
    panels=[]
    centers=[]
    # Pixel coordinates are read on the unscaled source raster.
    for i,(label,burnup,xshift,yshift,center_guide) in enumerate([
            ('a',0,0,0,686),('b',.0075,922,0,738),
            ('c',.015,0,753,705),('d',.036,922,753,701)]):
        xticks=np.array([120.5,265.5,408.5,553.5,699.0])+xshift
        yticks=np.array([15.5,90.5,165.5,240.5,316.0,391.5,465.5])+yshift
        xf=np.polyfit(xticks,[0,500,1000,1500,2000],1)
        tf=np.polyfit(yticks,[740,720,700,680,660,640,620],1)
        points=[]
        for x in range(125+xshift,745+xshift):
            radius=float(np.polyval(xf,x))
            guide_t=center_guide-(center_guide-627)*(radius/2170)**2
            guide_y=(guide_t-tf[1])/tf[0]
            lo=max(20+yshift,int(guide_y-30));hi=min(461+yshift,int(guide_y+31))
            ys=np.flatnonzero(grey[lo:hi,x])+lo
            if not len(ys):
                continue
            groups=np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)
            selected=min(groups,key=lambda g:abs(np.median(g)-guide_y))
            if len(selected)>7 or selected[0]==lo or selected[-1]==hi-1:
                continue
            y=float(np.median(selected))
            points.append((radius,float(np.polyval(tf,y)),x,y))
        points=np.asarray(points)
        excluded=[]
        # Reject isolated neutral antialias pixels on colored curves. This
        # removes measured pixels; it never synthesizes replacement points.
        for _ in range(2):
            guide_t=center_guide-(center_guide-627)*(points[:,0]/2170)**2
            offsets=points[:,3]-(guide_t-tf[1])/tf[0]
            keep=np.array([abs(offsets[j]-np.median(offsets[np.abs(points[:,2]-x)<25]))<=3
                           for j,x in enumerate(points[:,2])])
            excluded.extend(points[~keep].tolist())
            points=points[keep]
        write_csv(ref/f'fig6_{label}_excluded_pixels.csv',
            ['r_um','T_C','pixel_x','pixel_y'],excluded)
        if len(points)<200 or points[-1,0]-points[0,0]<2000:
            raise RuntimeError(f'Incomplete Fig. 6 panel {label} temperature extraction')
        write_csv(ref/f'fig6_{label}_temperature.csv',
            ['r_um','T_C','pixel_x','pixel_y'],points)
        near_center=points[points[:,0]<40]
        if len(near_center)<2:
            raise RuntimeError(f'Missing center pixels in Fig. 6 panel {label}')
        center=float(np.median(near_center[:,1]))
        centers.append((label,burnup,center,near_center[:,0].min(),near_center[:,0].max(),len(near_center)))
        panels.append(dict(panel=label,burnup=burnup,x_tick_pixels=xticks.tolist(),
            temperature_tick_pixels=yticks.tolist(),x_fit=xf.tolist(),temperature_fit=tf.tolist(),
            source_pixels=len(points),rejected_isolated_pixels=len(excluded),radius_range_um=points[[0,-1],0].tolist(),
            maximum_gap_um=float(np.diff(points[:,0]).max()),center_reading_C=center))
    write_csv(ref/'fig6_centers.csv',
        ['panel','burnup','T_C','sample_r_min_um','sample_r_max_um','sample_count'],centers)
    report=dict(source='Hirschhorn 2019 Fig. 6, PDF page 8 / journal p. 150',
        comparison_context='Optimized published model; Step1_7 retains unit modifiers. Temperature trend context only.',
        source_image_size=[1777,1475],panels=panels,
        pixel_selection='Neutral grey, 165<RGB mean<230, RGB spread<3; exclude pixels within 3 pixels of dark ink; broad source-only guide +/-30 pixels; discard offsets more than 3 pixels from the local median in a 49-pixel window, twice.',
        center_method='Median of retained source temperature pixels at r<40 um; no extrapolation to r=0.',
        reading_estimate_K=.5,reading_estimate_radius_um=5,
        uncertainty_note='Raster reading estimates, not experimental uncertainty or reproduction thresholds.',
        overlays='Connect retained source coordinates; no extrapolation or simulated data in extraction.')
    (ref/'fig6_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__ == '__main__':
    main()
