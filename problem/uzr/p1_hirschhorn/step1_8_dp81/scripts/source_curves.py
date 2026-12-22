"""Trace source prediction curves and resolved PIE star centers from source rasters.

The guides below are SOURCE-image coordinates, never simulation coordinates.
Extraction rejects ambiguous pixels and retains the measured coordinates.
"""
import json
import numpy as np
from source_temperature import write_csv


def trace(rgb,guides,x_range,y_range,max_height=12,half_width=10,excluded_x=()):
    dark=rgb.max(2)<110;points=[];excluded=[]
    guides=np.asarray(guides,float)
    for x in range(*x_range):
        if any(lo<=x<=hi for lo,hi in excluded_x):
            excluded.append((x,'annotated_occlusion'));continue
        guide=np.interp(x,guides[:,0],guides[:,1])
        lo=max(y_range[0],int(guide-half_width));hi=min(y_range[1],int(guide+half_width+1))
        ys=np.flatnonzero(dark[lo:hi,x])+lo
        if not len(ys): excluded.append((x,'no_ink'));continue
        groups=np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)
        group=min(groups,key=lambda g:abs(np.median(g)-guide))
        if len(group)>max_height or group[0]==lo or group[-1]==hi-1:
            excluded.append((x,'wide_or_clipped_ink'));continue
        points.append((x,float(np.median(group))))
    return np.asarray(points),excluded


def fig4(rgb,ref):
    xf=np.polyfit([140.5,317,493,669,845],[0,500,1000,1500,2000],1)
    cf=np.polyfit([15.5,123.5,232,340.5,449.5,558],[1,.8,.6,.4,.2,0],1)
    tf=np.polyfit([42.5,179,314.5,449.5],[700,680,660,640],1)
    r,g,b=rgb[:,:,0],rgb[:,:,1],rgb[:,:,2]
    masks=dict(alpha=(b>r+15)&(b>g+5),beta=(g>r+12)&(g>b+12),gamma=(r>g+12)&(b>g+12))
    curves={}
    for name,mask in masks.items():
        points=[]
        for x in range(144,903):
            ys=np.flatnonzero(mask[12:561,x])+12
            if len(ys): points.append((x,float(np.median(ys))))
        p=np.asarray(points);curves[name]=np.column_stack((np.polyval(xf,p[:,0]),np.polyval(cf,p[:,1])))
        write_csv(ref/f'fig4_{name}.csv',['r_um','fraction','pixel_x','pixel_y'],
            np.column_stack((np.polyval(xf,p[:,0]),np.polyval(cf,p[:,1]),p)))
    gamma=curves['gamma'];i=np.flatnonzero((gamma[:-1,1]>.75)&(gamma[1:,1]<.75))[0]
    marker=np.interp(.75,gamma[i:i+2,1][::-1],gamma[i:i+2,0][::-1])
    grid=np.arange(1500,1800,1.)
    delta=np.interp(grid,curves['alpha'][:,0],curves['alpha'][:,1])-np.interp(grid,curves['beta'][:,0],curves['beta'][:,1])
    ab=np.interp(0,delta,grid)
    write_csv(ref/'phase_targets.csv',['quantity','paper','unit'],[
        ('gamma_edge_phi_0.75',marker,'um'),('alpha_beta_equal',ab,'um'),
        ('phi_at_1250_um',np.interp(1250,gamma[:,0],gamma[:,1]),'1'),
        ('phi_at_1900_um',np.interp(1900,gamma[:,0],gamma[:,1]),'1')])
    guides=[[144,319],[250,320],[350,322],[400,324],[440,327],[455,331],
            [462,338],[467,358],[470,407],[473,442],[479,431],[490,439],[510,441],
            [515,456],[520,465],[525,482.5],[530,518],[540,547],[548,549],[600,550],[612,550],
            [616,542],[619,517],[622,482],[626,463],[632,471],[640,464],[660,459],
            [690,449],[710,424],[718,419],[727,430],[741,436],[760,438],[800,438],
            [850,438],[880,439],[893,439],[898,448],[901,520],[904,547]]
    p,excluded=trace(rgb,guides,(144,902),(16,557),max_height=8,half_width=9)
    steep,steep_excluded=trace(rgb,guides,(515,526),(435,510),max_height=22,half_width=13)
    p=p[(p[:,0]<515)|(p[:,0]>525)];p=np.vstack((p,steep));p=p[np.argsort(p[:,0])]
    excluded=[v for v in excluded if v[0]<515 or v[0]>525]+steep_excluded
    write_csv(ref/'fig4_zr.csv',['r_um','c_Zr','pixel_x','pixel_y'],
        np.column_stack((np.polyval(xf,p[:,0]),np.polyval(cf,p[:,1]),p)))
    write_csv(ref/'fig4_zr_guides.csv',['pixel_x','pixel_y'],guides)
    write_csv(ref/'fig4_zr_exclusions.csv',['pixel_x','reason'],excluded)
    # Grey temperature pixels, isolated from dark stars and colored phase curves.
    grey=(rgb.max(2)-rgb.min(2)<3)&(rgb.mean(2)>165)&(rgb.mean(2)<230)
    dark=rgb.min(2)<120;pad=np.pad(dark,3,constant_values=True);near=np.zeros_like(dark)
    for dy in range(7):
        for dx in range(7): near|=pad[dy:dy+dark.shape[0],dx:dx+dark.shape[1]]
    grey&=~near;temp=[]
    for x in range(145,903):
        rad=np.polyval(xf,x);guideT=701.5-74.5*(rad/2170)**2;guide=(guideT-tf[1])/tf[0]
        lo=max(20,int(guide-28));hi=min(555,int(guide+29))
        ys=np.flatnonzero(grey[lo:hi,x])+lo
        if len(ys): temp.append((rad,np.polyval(tf,np.median(ys)),x,float(np.median(ys))))
    temp=np.asarray(temp)
    for _ in range(2):
        offsets=temp[:,3]-((701.5-74.5*(temp[:,0]/2170)**2)-tf[1])/tf[0]
        keep=[abs(offsets[j]-np.median(offsets[np.abs(temp[:,2]-x)<25]))<3 for j,x in enumerate(temp[:,2])]
        temp=temp[keep]
    write_csv(ref/'fig4_temperature.csv',['r_um','T_C','pixel_x','pixel_y'],temp)
    stars=star_centers(rgb)
    write_csv(ref/'fig4_pie.csv',['r_um','c_Zr','pixel_x','pixel_y','template_score'],
        np.column_stack((np.polyval(xf,stars[:,0]),np.polyval(cf,stars[:,1]),stars)))
    report=dict(source='Hirschhorn 2019 Fig. 4, PDF p. 7 / journal p. 149',raster_size=[1033,764],
        radial_tick_pixels=[140.5,317,493,669,845],fraction_tick_pixels=[15.5,123.5,232,340.5,449.5,558],
        temperature_tick_pixels=[42.5,179,314.5,449.5],x_fit=xf.tolist(),fraction_fit=cf.tolist(),temperature_fit=tf.tolist(),
        zr_retained=len(p),zr_radius_domain_um=np.polyval(xf,p[[0,-1],0]).tolist(),
        zr_max_gap_um=float(np.max(np.diff(np.polyval(xf,p[:,0])))),temperature_retained=len(temp),pie_resolved_stars=len(stars),
        guides='Manually read SOURCE-image locations; dark pixels within +/-9 pixels, reject ink thicker than 8 pixels and corridor-edge hits; source-only steep segment x=515..525 permits 22 pixels within a +/-13-pixel corridor.',
        pie_method='Matched binary star template at source pixel (293,274); score >=0.78, at least 78% foreground overlap; nonmaximum suppression within 7 pixels. Resolved subset only, not all original microprobe measurements.',
        reading_estimates=dict(radius_um=5,atom_fraction=.01,temperature_K=.5),
        uncertainty_note='Graphical reading estimates; no experimental error bars or reproduction acceptance limits.')
    (ref/'fig4_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


def star_centers(rgb):
    # The isolated high star is a source-only glyph template.
    dark=rgb.max(2)<110
    template=dark[267:282,286:301]
    if template.sum()<20: raise RuntimeError('Star template is empty or misaligned')
    windows=np.lib.stride_tricks.sliding_window_view(dark[250:558,143:901],(15,15))
    foreground=(windows*template).sum((-1,-2))/template.sum()
    background=(windows*(~template)).sum((-1,-2))/(~template).sum()
    score=foreground-.25*background
    yy,xx=np.where((score>=.78)&(foreground>=.78))
    candidates=sorted([(int(x+150),int(y+257),float(score[y,x])) for y,x in zip(yy,xx)],key=lambda v:-v[2])
    chosen=[]
    for x,y,value in candidates:
        if all((x-a)**2+(y-b)**2>49 for a,b,_ in chosen): chosen.append((x,y,value))
    return np.asarray(sorted(chosen))


def fig7(rgb,ref):
    dark=rgb.max(2)<110;reports=[]
    specifications=[
        ('a',[157.5,318.5,477.5,637,798.5],[0,500,1000,1500,2000],[162.5,440.5],[-14,-15],(162,848),(10,479),(152,159),'r_um','D_m2_s'),
        ('b',[1043.5,1211.5,1378.5,1546.5,1711.5],[0,500,1000,1500,2000],[30.5,122.5,214.5,306.5,398.5],[-50,-55,-60,-65,-70],(1048,1766),(10,479),(172,179),'r_um','Q_kJ_mol')]
    for label,xt,xv,yt,yv,xrange,yrange,averageband,xname,yname in specifications:
        xf=np.polyfit(xt,xv,1);yf=np.polyfit(yt,yv,1);points=[]
        for x in range(*xrange):
            ys=np.flatnonzero(dark[yrange[0]:yrange[1],x])+yrange[0]
            ys=ys[(ys<averageband[0])|(ys>averageband[1])]
            if not len(ys): continue
            groups=np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)
            group=max(groups,key=len)
            if len(group)>20 or group[0]<=yrange[0] or group[-1]>=yrange[1]-1: continue
            points.append((x,float(np.median(group))))
        p=np.asarray(points);y=np.polyval(yf,p[:,1]);y=10**y if label=='a' else y
        write_csv(ref/f'fig7_{label}.csv',[xname,yname,'pixel_x','pixel_y'],np.column_stack((np.polyval(xf,p[:,0]),y,p)))
        reports.append(dict(panel=label,x_tick_pixels=xt,y_tick_pixels=yt,x_fit=xf.tolist(),y_fit=yf.tolist(),
            y_scale='log10' if label=='a' else 'linear',retained=len(p),excluded_average_band_pixels=averageband))
    cguides=[[162,1260],[180,1245],[190,1214],[205,1178],[230,1115],[250,1032],[270,946],[290,847],
        [300,780],[303,786],[310,870],[320,906],[326,900],[335,914],[345,942],[360,1014],[370,1075],
        [385,1138],[400,1168],[445,1195],[500,1206],[600,1218],[700,1225],[846,1231]]
    dguides=[[1048,809],[1063,808],[1068,815],[1080,860],[1100,945],[1130,1040],[1160,1154],
        [1191,1260],[1195,1230],[1200,1175],[1208,1124],[1216,1126],[1230,1115],[1250,1094],
        [1265,1060],[1274,1000],[1285,875],[1300,849],[1320,830],[1345,813],[1450,796],[1560,786],[1660,780],[1764,776]]
    for label,xt,yt,yv,guides,xrange,occlusions,yname in [
        ('c',[157.5,254,350,446.5,542.5,639,735.5,831.5],[769,836.5,903.5,968.5,1035.5,1102.5,1169.5,1234.5],np.arange(8,0,-1)*1e-14,cguides,(162,848),[(298,305),(443,449)],'D_m2_s'),
        ('d',[1043.5,1144.5,1244.5,1345.5,1447.5,1548.5,1648.5,1749.5],[823.5,932.5,1041.5,1150.5,1259.5],[-60,-65,-70,-75,-80],dguides,(1048,1766),[(1189,1197),(1342,1349)],'Q_kJ_mol')]:
        xf=np.polyfit(xt,np.arange(0,4,.5),1);yf=np.polyfit(yt,yv,1)
        p,excluded=trace(rgb,guides,xrange,(760,1285),max_height=24,half_width=22,excluded_x=occlusions)
        write_csv(ref/f'fig7_{label}.csv',['burnup_at_percent',yname,'pixel_x','pixel_y'],
            np.column_stack((np.polyval(xf,p[:,0]),np.polyval(yf,p[:,1]),p)))
        write_csv(ref/f'fig7_{label}_guides.csv',['pixel_x','pixel_y'],guides)
        write_csv(ref/f'fig7_{label}_exclusions.csv',['pixel_x','reason'],excluded)
        reports.append(dict(panel=label,x_tick_pixels=xt,y_tick_pixels=yt,x_fit=xf.tolist(),y_fit=yf.tolist(),y_scale='linear',retained=len(p),occlusions=occlusions))
    report=dict(source='Hirschhorn 2019 Fig. 7, PDF p. 9 / journal p. 151',raster_size=[1772,1458],panels=reports,
        procedure='Dark source pixels only. Panels a,b exclude dashed-average rows; c,d use source-only guides and exclude dotted burnup markers. No model values are used.',
        average_note='Source says radial average but does not specify integration weights. Analysis reports both dr and RZ averages.',
        reading_estimate='Approximately 2 pixels vertically; 5 um radially; 0.02 at.% in burnup. These are tracing estimates, not publication-agreement thresholds.')
    (ref/'fig7_digitization.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


def fig6_centers(rgb,ref):
    """Read near-axis black-prediction ink; preserve actual selected coordinates."""
    dark=rgb.max(2)<110;rows=[]
    for label,burnup,xshift,yshift,guide in [('a',0,0,0,363.5),('b',.0075,922,0,327.5),
            ('c',.015,0,753,298),('d',.036,922,753,265)]:
        xf=np.polyfit(np.array([120.5,265.5,408.5,553.5,699])+xshift,[0,500,1000,1500,2000],1)
        cf=np.polyfit(np.array([19.5,108,196.5,284.5,372.5,461])+yshift,[1,.8,.6,.4,.2,0],1)
        points=[]
        for x in range(125+xshift,151+xshift):
            lo=int(yshift+guide-6);hi=int(yshift+guide+7)
            ys=np.flatnonzero(dark[lo:hi,x])+lo
            if not len(ys): continue
            groups=np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)
            g=min(groups,key=lambda a:abs(np.median(a)-(guide+yshift)))
            if len(g)>6 or g[0]==lo or g[-1]==hi-1: continue
            y=float(np.median(g));points.append((np.polyval(xf,x),np.polyval(cf,y),x,y))
        if len(points)<5: raise RuntimeError(f'Insufficient near-axis Zr pixels in Fig6 {label}')
        points=np.asarray(points)
        write_csv(ref/f'fig6_{label}_center_zr_pixels.csv',['r_um','c_Zr','pixel_x','pixel_y'],points)
        rows.append((label,burnup,float(np.median(points[:,1])),float(points[:,0].min()),float(points[:,0].max()),len(points)))
    write_csv(ref/'fig6_zr_centers.csv',['panel','burnup','c_Zr','r_min_um','r_max_um','sample_count'],rows)
