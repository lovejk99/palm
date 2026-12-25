"""Extract the vector overlays of Jung Fig. 3a and the P=0 paths in Fig. 5."""
import re
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

from heat import ROOT, REF, RADIUS, digest, table, write_json

PAPER = ROOT.parents[3] / "doc/paper_Jung_2025"
# Crop in SVG points, tick group origin, labeled limits, data column, units.
PANELS = {
    "3a": ((72, 60, 276, 239), (95, 187), (0, 1), None, "fraction"),
    "5a": ((74, 52, 272, 213), (101, 182.5), (0, .6), "c", "fraction (axis says at.%)"),
    "5b": ((323, 52, 528, 213), (355, 182.5), (900, 1000), "T_K", "K"),
    "5c": ((73, 221, 272, 383), (101, 352), (0, .05), "k_W_mm_K", "W/(mm K)"),
    "5d": ((323, 221, 528, 383), (355, 352), (0, 1), "phi", "fraction"),
}
RED = "rgb(100%,0%,0%)"
INITIAL = {"c": "rgb(0%,0%,0%)", "eta_alpha": RED, "eta_beta": "rgb(0%,0%,100%)",
           "phi": "rgb(100%,64.704895%,0%)"}
DPI = 432


def lines(root):
    """Read straight polylines and their Cairo affine transforms in SVG point units."""
    for e in root.iter():
        if not e.tag.endswith("}path") or "stroke-width:" not in e.get("style", ""):
            continue
        d = e.get("d", "")
        if d.count("M") != 1 or "L" not in d or re.search("[A-DF-KN-Z]", d):
            continue
        local = np.array(d.replace("M", " ").replace("L", " ").split(), float).reshape(-1, 2)
        transform = e.get("transform", "matrix(1,0,0,1,0,0)")
        matrix = np.fromstring(transform[7:-1], sep=",").reshape(3, 2)
        page = local @ matrix[:2] + matrix[2]
        style = dict(s.strip().split(":", 1) for s in e.get("style").split(";") if ":" in s)
        yield e, style, local, page


def calibrate(paths, panel):
    """Use the first and last ticks, not the right frame, which is beyond u=1."""
    x0, y0 = PANELS[panel][1]
    xt, yt = [], []
    for _, _, _, points in paths:
        if len(points) != 2:
            continue
        (x, y), (xx, yy) = points
        if abs(y-y0) < 1 and x0-1 < x < x0+160 and abs(xx-x) < .01 and 1 < yy-y < 1.5:
            xt.append(x)
        if abs(x-x0) < 1 and y0-121 < y < y0+1 and abs(yy-y) < .01 and 1 < x-xx < 1.5:
            yt.append(y)
    xt, yt = np.sort(xt), np.sort(yt)[::-1]
    if len(xt) != 6 or len(yt) != (7 if panel == '5a' else 6):
        raise ValueError(f"Unrecognized tick layout in Fig. {panel}: {xt}, {yt}")
    for ticks in (xt, yt):
        if np.max(np.abs(ticks - np.linspace(ticks[0], ticks[-1], len(ticks)))) > .01:
            raise ValueError("Nonuniform ticks in the SVG")
    v0, v1 = PANELS[panel][2]
    return dict(u_ticks=np.linspace(0, 1, 6).tolist(), x_pt=xt.tolist(),
                ordinate_ticks=np.linspace(v0, v1, len(yt)).tolist(), y_pt=yt.tolist(),
                units=PANELS[panel][-1])


def coordinates(page, axes):
    xt, yt = axes["x_pt"], axes["y_pt"]
    v0, v1 = axes["ordinate_ticks"][0], axes["ordinate_ticks"][-1]
    u = (page[:, 0]-xt[0])/(xt[-1]-xt[0])
    y = v0 + (v1-v0)*(page[:, 1]-yt[0])/(yt[-1]-yt[0])
    return u, y


def extract(paths, panel, field, color, axes, parents, clips):
    xt, yt = axes["x_pt"], axes["y_pt"]
    matches = [(e, s, loc, p) for e, s, loc, p in paths
               if s.get("stroke") == color and abs(p[0, 0]-xt[0]) < .01
               and abs(p[-1, 0]-xt[-1]) < .3 and yt[-1]-.01 <= p[0, 1] <= yt[0]+.01
               and ("stroke-dasharray" in s) == panel.startswith("5")]
    if len(matches) != 1:
        raise ValueError(f"Found {len(matches)} paths in {panel} for {field}")
    e, style, local, page = matches[0]
    clip = parents[e].attrib["clip-path"][5:-1]
    raw, y = coordinates(page, axes)
    u = raw.copy()
    if abs(u[0]) > 1e-6 or np.any(np.diff(u) <= 0):
        raise ValueError(f"Unexpected radial path in panel {panel}")
    u[0] = 0.
    visible = np.ones(len(y), dtype=bool)
    border = None
    extra = {}
    if panel == "5c":
        visible = y <= .05
        j = int(visible.sum())
        if j == len(y) or not visible[:j].all():
            raise ValueError("Missing or invalid conductivity continuation")
        border = np.interp(.05, y[j-1:j+1], u[j-1:j+1])
        extra["k_W_m_K"] = y*1000
    suffix = field if panel == "3a" else "zero_porosity"
    path = REF / f"fig{panel}_{suffix}.csv"
    table(path, local_x=local[:, 0], local_y=local[:, 1], page_x_pt=page[:, 0],
          page_y_pt=page[:, 1], u_raw=raw, u=u, r_m=u*RADIUS, visible=visible.astype(int),
          **{field: y}, **extra)
    print(path.name, len(u), "vertices,", int(visible.sum()), "in frame,",
          f"u_end={u[-1]:.9f}, first={y[0]:.8g}, last={y[-1]:.8g}, crossing={border}")
    return path.stem, dict(csv_sha256=digest(path), transform=e.get("transform"),
        stroke=style["stroke"], dash=style.get("stroke-dasharray", "solid"),
        width_local=float(style["stroke-width"]), svg_clip_id=clip, svg_clip_path=clips[clip],
        vertices=len(u), visible=int(visible.sum()), u_last=u[-1],
        upper_clip_crossing_u=border, center=y[0], last=y[-1])


def pie(root, axes):
    """Use the one copy in Fig. 5a. Do not count the repeated squares in Fig. 3a."""
    centers, transforms, excluded = [], set(), []
    # White rounded legend rectangle in the local page 7 vector artwork.
    legend = (203.039062, 260.101562, 64.136719, 97.855469)
    for e in root.iter():
        d = e.get("d", "")
        if not ("fill:rgb(0%,0%,0%)" in e.get("style", "") and "stroke-width:" in e.get("style", "")
                and d.count("L") == 3 and " Z " in d and e.get("transform")):
            continue
        local = np.array(d.split(" Z ")[0].replace("M", " ").replace("L", " ").split(),
                         float).reshape(4, 2)
        matrix = np.fromstring(e.get("transform")[7:-1], sep=",").reshape(3, 2)
        page = local @ matrix[:2] + matrix[2]
        x, y = page.mean(axis=0)
        if 100 < x < 256 and 62 < y < 183 and np.all(abs(np.ptp(page, axis=0)-2.55) < .04):
            if legend[0] <= x <= legend[1] and legend[2] <= y <= legend[3]:
                excluded.append([float(x), float(y)])
                continue
            centers.append([*local.mean(axis=0), x, y])
            transforms.add(e.get("transform"))
    if len(excluded) != 1 or not centers:
        raise ValueError("Unrecognized Fig. 5a legend or missing PIE markers")
    data = np.array(centers)
    u, c = coordinates(data[:, 2:], axes)
    if not np.all((u >= 0) & (u <= 1)):
        raise ValueError("Experimental point outside model coverage")
    path = REF/"fig5a_pie.csv"
    table(path, local_x=data[:, 0], local_y=data[:, 1], page_x_pt=data[:, 2],
          page_y_pt=data[:, 3], u=u, r_m=u*RADIUS, c=c)
    print(path.name, len(data), "PIE symbols")
    return dict(vertices=len(data), transforms=sorted(transforms), csv_sha256=digest(path),
                legend_box_xmin_xmax_ymin_ymax_pt=legend, excluded_legend_xy_pt=excluded,
                source="Black filled square centers in Fig. 5a. Chang et al. (1994), Fig. II.2 as replotted by Jung.")


def image_offset(panel, axes):
    """Register PNG to the SVG axes for display only, using the dark frame strokes."""
    gray = np.array(Image.open(REF/f"jung_fig{panel}.png").convert("L"), float)
    # The zero tick in 3a sits above its lower frame.
    y0 = 186.832031 if panel == "3a" else axes["y_pt"][0]
    xy = np.array([axes["x_pt"][0], y0])*axes["px_per_svg_pt"]-axes["crop_origin_px"]
    offset = []
    for p, image in zip(xy, [gray, gray.T]):
        band = np.arange(round(p)-8, round(p)+9)
        dark = 255-np.median(image[:, band], axis=0)
        if max(dark) < 80:
            raise ValueError("Cannot locate plot frame in crop")
        offset.append(float(np.average(band, weights=dark)-p))
    return offset


def main():
    REF.mkdir(exist_ok=True)
    for fig, page in (("3", "6"), ("5", "7")):
        cmd = ["pdftocairo", "-f", page, "-l", page]
        svg = REF/f"jung_fig{fig}_page.svg"
        subprocess.run(cmd+["-svg", str(PAPER), str(svg)], check=True)
        root = ET.parse(svg).getroot()
        parents = {child: p for p in root.iter() for child in p}
        clips = {e.get("id"): e[0].get("d") for e in root.iter() if e.tag.endswith("}clipPath")}
        paths = list(lines(root))
        width = float(root.get("width").removesuffix("pt"))
        scale = DPI/72*np.ceil(width)/width
        report = dict(paper="Jung et al. (2025), Annals of Nuclear Energy 224, 111679",
            doi="10.1016/j.anucene.2025.111679", pdf_page=int(page), pdf_sha256=digest(PAPER),
            svg_sha256=digest(svg), radius_m=RADIUS, dpi=DPI,
            renderer=subprocess.run(["pdftocairo","-v"], capture_output=True,
                                    text=True, check=True).stderr.splitlines()[0],
            method="Cairo SVG page points, y downward. Apply matrix to local pairs, calibrate first and last ticks. Snap u=0 within 1e-6.",
            exclusions="Select by panel, stroke, dash and horizontal span. Omit legend samples. Retain paths through dashes and overlaps. Fig. 5c clip stored separately.",
            uncertainty="SVG quantization about 1/256 point. Half-stroke widths are visual scales only.",
            panels={}, paths={})
        for panel, (crop, _, _, field, _) in PANELS.items():
            if not panel.startswith(fig):
                continue
            axes = calibrate(paths, panel)
            left, top, right, bottom = np.rint(np.array(crop)*scale).astype(int)
            subprocess.run(cmd+["-png", "-singlefile", "-r", str(DPI), "-x", str(left),
                "-y", str(top), "-W", str(right-left), "-H", str(bottom-top),
                str(PAPER), str(REF/f"jung_fig{panel}")], check=True)
            axes.update(crop_origin_px=[int(left), int(top)], px_per_svg_pt=float(scale))
            axes["png_frame_offset_px"] = image_offset(panel, axes)
            report["panels"][panel] = axes
            for key, color in (INITIAL if fig == "3" else {field: RED}).items():
                name, record = extract(paths, panel, key, color, axes, parents, clips)
                report["paths"][name] = record
            if panel == "5a":
                report["paths"]["fig5a_pie"] = pie(root, axes)
        write_json(REF/f"fig{fig}_digitization.json", report)


if __name__ == "__main__":
    main()
