"""Source-only extraction of the four temperature curves in Hirschhorn Fig. 6.

Called by digitize.py. Writes original pixels, exclusions and calibration.
"""
import base64
import csv
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]


def write_csv(path,header,values):
    with path.open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(header);writer.writerows(values)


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
        comparison_context='Optimized published DP-81 model; compare with Step1_8 and its documented parameter interpretation.',
        source_image_size=[1777,1475],panels=panels,
        pixel_selection='Neutral grey, 165<RGB mean<230, RGB spread<3; exclude pixels within 3 pixels of dark ink; broad source-only guide +/-30 pixels; discard offsets more than 3 pixels from the local median in a 49-pixel window, twice.',
        center_method='Median of retained source temperature pixels at r<40 um; no extrapolation to r=0.',
        reading_estimate_K=.5,reading_estimate_radius_um=5,
        uncertainty_note='Raster reading estimates, not experimental uncertainty or reproduction thresholds.',
        overlays='Connect retained source coordinates; no extrapolation or simulated data in extraction.')
    (ref/'fig6_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

