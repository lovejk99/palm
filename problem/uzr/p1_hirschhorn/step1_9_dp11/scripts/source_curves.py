"""Extract Fig. 5 curves and resolved PIE stars using source-image coordinates."""
import csv
import json
import numpy as np


def write_csv(path, header, rows):
    with path.open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def trace(rgb, guides):
    dark = rgb.max(2) < 110
    points, excluded = [], []
    guides = np.asarray(guides)
    for x in range(144, 903):
        center = np.interp(x, guides[:, 0], guides[:, 1])
        steep = 499 <= x <= 519 or 626 <= x <= 640 or 872 <= x <= 897
        half, maximum = (40, 65) if steep else (10, 11)
        if 504 <= x <= 509:
            half, maximum = 120, 130
        lo, hi = max(17, int(center-half)), min(557, int(center+half+1))
        ink = np.flatnonzero(dark[lo:hi, x])+lo
        if not len(ink):
            excluded.append((x, 'no_ink'))
            continue
        groups = np.split(ink, np.flatnonzero(np.diff(ink)>1)+1)
        group = min(groups, key=lambda g:abs(np.median(g)-center))
        if len(group)>maximum or group[0]==lo or group[-1]==hi-1:
            excluded.append((x, 'wide_or_clipped_ink'))
            continue
        points.append((x, float(np.median(group))))
    return np.asarray(points), excluded


def star_centers(rgb):
    dark = rgb.max(2)<110
    # Isolated star at source pixel (179,351), below the central cluster.
    template = dark[344:359,172:187]
    if template.sum()<20:
        raise RuntimeError('Fig. 5 star template is empty')
    windows = np.lib.stride_tricks.sliding_window_view(dark[260:558,143:902], (15,15))
    foreground = (windows*template).sum((-1,-2))/template.sum()
    background = (windows*(~template)).sum((-1,-2))/(~template).sum()
    score = foreground-.25*background
    yy, xx = np.where((score>=.78)&(foreground>=.78))
    candidates = sorted([(int(x+150),int(y+267),float(score[y,x])) for y,x in zip(yy,xx)],key=lambda v:-v[2])
    chosen = []
    for x,y,value in candidates:
        if all((x-a)**2+(y-b)**2>49 for a,b,_ in chosen):
            chosen.append((x,y,value))
    return np.asarray(sorted(chosen))


def extract(rgb, ref):
    xf = np.polyfit([140.5,317,493,669,845],[0,500,1000,1500,2000],1)
    cf = np.polyfit([15.5,123.5,232,340.5,449.5,558],[1,.8,.6,.4,.2,0],1)
    tf = np.polyfit([82,154,227,299,372,444,516],[700,690,680,670,660,650,640],1)
    r,g,b = rgb[:,:,0],rgb[:,:,1],rgb[:,:,2]
    masks = dict(alpha=(b>r+15)&(b>g+5),beta=(g>r+12)&(g>b+12),gamma=(r>g+12)&(b>g+12))
    counts = {}
    for name,mask in masks.items():
        points = []
        for x in range(144,903):
            ys = np.flatnonzero(mask[12:561,x])+12
            if len(ys):
                points.append((x,float(np.median(ys))))
        p = np.asarray(points)
        write_csv(ref/f'fig5_{name}.csv',['r_um','fraction','pixel_x','pixel_y'],
                  np.column_stack((np.polyval(xf,p[:,0]),np.polyval(cf,p[:,1]),p)))
        counts[name] = len(p)
    guides = [[144,271],[250,272],[350,276],[400,281],[440,295],
              [470,318],[490,346],[500,355.5],[503,369],[505,400],[507,435],
              [510,518.5],[516,550],[550,551],[600,551],[622,550],
              [624,548.5],[626,548],[628,541.5],[630,527.5],[632,519],[634,498],
              [636,484],[640,489],[645,494],[660,487],[690,478],
              [710,465],[720,451.5],[725,439],[730,426],[740,406.5],[750,397.5],
              [755,397],[760,400],[765,409.5],[770,420],[780,441.5],[795,450],
              [810,450],[850,450],[870,447],
              [877,450],[882,481],[887,517],[892,540],[898,548],[902,548]]
    p,excluded = trace(rgb,guides)
    write_csv(ref/'fig5_zr.csv',['r_um','c_Zr','pixel_x','pixel_y'],
              np.column_stack((np.polyval(xf,p[:,0]),np.polyval(cf,p[:,1]),p)))
    write_csv(ref/'fig5_zr_guides.csv',['pixel_x','pixel_y'],guides)
    write_csv(ref/'fig5_zr_exclusions.csv',['pixel_x','reason'],excluded)
    grey = (rgb.max(2)-rgb.min(2)<3)&(rgb.mean(2)>165)&(rgb.mean(2)<230)
    dark = rgb.min(2)<120
    pad = np.pad(dark,3,constant_values=True)
    near = np.zeros_like(dark)
    for dy in range(7):
        for dx in range(7):
            near |= pad[dy:dy+dark.shape[0],dx:dx+dark.shape[1]]
    grey &= ~near
    temp = []
    for x in range(145,903):
        rad = np.polyval(xf,x)
        guideT = 706.5-69.5*(rad/2170)**2
        guide = (guideT-tf[1])/tf[0]
        lo,hi = max(20,int(guide-28)),min(555,int(guide+29))
        ys = np.flatnonzero(grey[lo:hi,x])+lo
        if len(ys):
            y = float(np.median(ys))
            temp.append((rad,np.polyval(tf,y),x,y))
    temp = np.asarray(temp)
    for _ in range(2):
        offsets = temp[:,3]-((706.5-69.5*(temp[:,0]/2170)**2)-tf[1])/tf[0]
        keep = [abs(offsets[j]-np.median(offsets[np.abs(temp[:,2]-x)<25]))<3 for j,x in enumerate(temp[:,2])]
        temp = temp[keep]
    write_csv(ref/'fig5_temperature.csv',['r_um','T_C','pixel_x','pixel_y'],temp)
    stars = star_centers(rgb)
    write_csv(ref/'fig5_pie.csv',['r_um','c_Zr','pixel_x','pixel_y','template_score'],
              np.column_stack((np.polyval(xf,stars[:,0]),np.polyval(cf,stars[:,1]),stars)))
    report = dict(source='Hirschhorn (2019), A study of constituent redistribution in U–Zr fuels using quantitative phase-field modeling and sensitivity analysis; Fig. 5; PDF p. 8 / journal p. 150',
                  raster_size=[1033,764], radial_tick_pixels=[140.5,317,493,669,845],
                  fraction_tick_pixels=[15.5,123.5,232,340.5,449.5,558],
                  temperature_tick_pixels=[82,154,227,299,372,444,516],
                  x_fit=xf.tolist(),fraction_fit=cf.tolist(),temperature_fit=tf.tolist(),
                  zr_points=len(p),phase_points=counts,temperature_points=len(temp),resolved_PIE_stars=len(stars),
                  zr_radius_domain_um=np.polyval(xf,p[[0,-1],0]).tolist(),
                  zr_max_gap_um=float(np.max(np.diff(np.polyval(xf,p[:,0])))),
                  guides='Manual source-image positions, used only to locate ink. Values come from retained ink pixels. Ordinary groups wider than 11 pixels or clipped at the corridor edge are rejected. Steep source segments x=499..519, 626..640 and 872..897 permit 65 pixels within +/-40 pixels; nearly vertical x=504..509 permits 130 within +/-120. Overlapping experimental symbols limit local accuracy.',
                  temperature_method='Grey pixels isolated from dark or colored ink; a source-only approximate parabola locates a corridor, and local outlier rejection removes axis/glyph contamination. Coordinates come from pixels, not the guide.',
                  PIE_method='15 by 15 source star template at (179,351); foreground overlap >=0.78 and score >=0.78; suppress centers within 7 pixels. Resolved subset only.',
                  reading_estimates=dict(radius_um=5,atom_fraction=.01,temperature_K=.5),
                  limitations='Graphical reading estimates, not experimental uncertainties or agreement criteria; gaps are retained and shown by the overlay.')
    (ref/'fig5_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
