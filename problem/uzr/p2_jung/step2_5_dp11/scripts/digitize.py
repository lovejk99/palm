"""Read the page 6 DP-11 raster in Jung et al. (2025), independent of PALM."""
import shutil
import subprocess
import tempfile

import numpy as np
from PIL import Image

from heat import ROOT, REF, RADIUS, digest, table, write_json

PAPER = ROOT.parents[3]/"doc/paper_Jung_2025"
# Zero-based pixel centers on the embedded JPEG. Positive y points down.
XT = (94.5, 241., 387.5, 534., 680.5, 827.5)
YT = (596., 491.5, 387., 282.5, 178., 73.5)
ZONES = (476., 624.)
# Inclusive rectangles of visible neutral Zr ink. Restrict y as well as x to
# separate the thin line from the thick, touching black data symbols.
WINDOWS = [(106,113,338,345), (128,135,338,345), (318,322,328,335),
           (351,459,310,331), (460,464,311,344), (465,468,320,395),
           (479,506,428,473), (507,514,452,517), (515,519,480,533),
           (522,525,549,565), (549,554,586,591), (568,604,583,591),
           (616,621,467,535), (627,642,472,498), (643,702,481,492),
           (741,754,499,539), (755,797,525,593), (808,827,576,593)]

# Candidate square centers read manually before testing visible edges. Isolated boxes
# are about 14 x 14 px. For touching boxes use a visible corner and fragments
# of both edge directions. Do not seed points in the interior of a dark band.
# Two PIE squares at the same x and distinct y are separate observations.
CANDIDATES = [
    (109.5,356.5),(118.5,355.5),(120.5,343.5),(123.5,366.5),(133.5,397.5),
    (138.,325.5),(143.,340.5),(149.5,322.5),(156.5,343.5),(165.5,348.5),
    (172.5,356.5),(180.5,358.5),(182.5,337.5),(197.,349.5),(199.,342.5),
    (217.5,339.5),(219.5,349.5),(237.5,351.5),(243.5,335.5),(252.5,349.5),
    (287.5,347.5),(296.5,334.5),(307.5,346.5),(310.,334.5),(312.5,361.5),
    (340.5,364.5),(343.5,335.),(349.5,346.5),(349.5,369.5),(358.5,390.5),
    (360.5,338.5),(370.5,358.5),(377.5,394.5),(382.5,352.5),(392.5,374.5),
    (397.5,388.5),(406.5,346.5),(415.5,355.5),(417.5,377.5),(428.5,393.5),
    (432.5,337.5),(443.5,511.5),(451.5,520.5),(469.5,545.5),(474.5,562.5),
    (483.5,537.5),(492.5,566.5),(498.5,547.5),(509.5,588.5),(512.5,562.5),
    (525.,540.5),(530.5,573.5),(558.5,552.5),(573.5,557.5),(582.,571.5),
    (590.5,544.5),(592.5,524.5),(596.5,555.5),(612.5,580.5),(629.,574.),
    (637.5,542.5),(646.5,574.5),(649.5,545.5),(656.5,527.5),(666.5,552.5),
    (669.5,546.5),(675.5,511.5),(679.5,500.5),(686.5,500.5),(696.5,520.5),
    (707.5,468.5),(711.5,492.5),(715.5,475.5),(731.5,486.5),(735.5,511.5),
    (743.5,469.5),(751.5,488.5),(760.,474.5),(761.5,492.5),(772.5,485.5),
    (780.5,515.5),(791.5,479.5),(802.5,488.5),(814.5,522.5),(818.5,530.5)]


def coordinates(x, y):
    return ((np.asarray(x)-XT[0])/(XT[-1]-XT[0]),
            (np.asarray(y)-YT[0])/(YT[-1]-YT[0]))


def strokes(mask):
    """Yield only contiguous pieces. Blank columns remain gaps in every output."""
    rows = []
    for x in range(97, 828):
        if 474 <= x <= 478 or 622 <= x <= 626:
            continue
        y = np.flatnonzero(mask[:,x])
        if len(y):
            run = max(np.split(y,np.flatnonzero(np.diff(y)>1)+1),key=len)
            rows.append((x,(run[0]+run[-1])/2))
    if not rows:
        raise ValueError("Missing stroke")
    a = np.asarray(rows)
    pieces = np.split(a,np.flatnonzero(np.diff(a[:,0])>1)+1)
    return [p for p in pieces if len(p)>=4]


def masks(a):
    r,g,b = a.transpose(2,0,1)
    masks = {"eta_alpha":(r>g+65)&(r>b+65)&(g<142),
             "eta_beta":(b>r+60)&(b>g+60),
             "phi":(r>b+65)&(g>b+40)&(g>130)&(r>165)}
    # Red fraction at the left is hidden by the other strokes.
    masks["eta_alpha"][:,:434] = False
    area = np.zeros(a.shape[:2],bool)
    for x0,x1,y0,y1 in WINDOWS:
        area[y0:y1+1,x0:x1+1] = True
    masks["c"] = area & (a.max(2)<145) & (np.ptp(a,axis=2)<35)
    for mask in masks.values():
        mask[:69] = mask[601:] = False
    return masks


def reference_image():
    REF.mkdir(exist_ok=True)
    dst = REF/"jung_fig4.jpg"
    with tempfile.TemporaryDirectory(dir=REF) as temp:
        subprocess.run(["pdfimages","-f","6","-l","6","-j",str(PAPER),temp+"/page"],check=True)
        shutil.copyfile(temp+"/page-001.jpg",dst)
    a = np.asarray(Image.open(dst),float)
    if a.shape != (842,955,3):
        raise ValueError("Unexpected DP-11 page image")
    return dst,a


def main():
    path,a = reference_image()
    info = dict(paper="Jung, Kim and Chang (2025), Annals of Nuclear Energy 224, 111679",
        doi="10.1016/j.anucene.2025.111679",pdf_page=6,figure="4",pdf_sha256=digest(PAPER),
        image=path.name,image_sha256=digest(path),stream=1,shape=list(a.shape),
        axes=dict(x_px=XT,y_px=YT,ticks=np.linspace(0,1,6).tolist(),radius_m=RADIUS,
                  origin="Upper left, zero-based pixels. Both ordinates are fractions."),
        zone_x_px=ZONES,zone_u=coordinates(ZONES,0)[0].tolist(),black_windows=WINDOWS,
        method="Midpoint of longest qualifying vertical run. RGB masks in digitize.py. Keep runs of at least four columns. No filling gaps.",
        exclusions="Frame, key, vertical zone bands at x=474..478 and 622..626, obscured Zr and hidden red trace. PIE coordinates read separately.",
        uncertainty="Visual scale about 2 px each way, up to 3 px for touching squares. Greater ambiguity at steep transitions and overlaps.",
        paths={})
    for field,mask in masks(a).items():
        pieces = strokes(mask)
        x,y = np.concatenate(pieces).T
        labels = np.repeat(np.arange(len(pieces)),list(map(len,pieces)))
        u,v = coordinates(x,y)
        out = REF/f"fig4_{field}.csv"
        table(out,segment=labels,x_px=x,y_px=y,u=u,r_m=RADIUS*u,**{field:v})
        spans = [[int(p[0,0]),int(p[-1,0])] for p in pieces]
        info["paths"][field]=dict(csv_sha256=digest(out),vertices=len(x),spans_px=spans,
            coverage=sum((h-l)/(XT[-1]-XT[0]) for l,h in spans))
        print(field,len(x),spans)
    # Reject a candidate if one of its coordinates is determined only by the
    # location of a long horizontal/vertical band. For each side compare a
    # two-pixel inner strip with the adjacent two-pixel outer strip, using
    # the central 12 pixels along the side. Exposed ink is counted in pixels.
    ink = ((a.max(2)<150)&(np.ptp(a,axis=2)<46)).astype(int)
    candidates = []
    for x0,y0 in CANDIDATES:
        i,j = int(x0+.5),int(y0+.5)
        tile = ink[j-9:j+9,i-9:i+9]
        sides = [(w[2:4,3:-3].sum()-w[:2,3:-3].sum())/2
                 for w in (tile,tile.T,tile[::-1],tile.T[::-1])]
        candidates.append((x0,y0,max(sides[1::2]),max(sides[::2])))
    arr = np.asarray(candidates)
    keep = (arr[:,2:]>=3).all(axis=1)
    x,y,sx,sy = arr[keep].T
    u,c = coordinates(x,y)
    if not np.all((u>=0)&(u<=1)&(c>=0)&(c<=1)) or len(set(zip(x,y))) != len(x):
        raise ValueError("Out-of-frame or duplicate PIE center")
    out = REF/"fig4_pie.csv"
    table(out,x_px=x,y_px=y,u=u,r_m=RADIUS*u,c=c,edge_x_px=sx,edge_y_px=sy)
    info["paths"]["pie"]=dict(csv_sha256=digest(out),vertices=len(x),
        candidates=len(arr),rejected_xy_and_support_px=arr[~keep].tolist(),
        selection="At least three exposed pixels along one edge in each direction. Compare the two 12 by 2 px strips at the edge of a 14 px square.",
        method="Manual square-center readings. Use visible edges and the 14 px symbol width. Exclude unresolved overlaps. No inferred multiplicities.",
        source="Chang et al. (1994), Fig. II.3, as replotted in Jung Fig. 4. Resolved subset only.")
    write_json(REF/"fig4_digitization.json",info)
    print(len(x),"resolved PIE centers")


if __name__=="__main__":
    main()
