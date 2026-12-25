"""Extract Jung Fig. 5b,c vector centerlines from PDF page 7. No solver input or fit."""
import re
import subprocess
import xml.etree.ElementTree as ET

import numpy as np

from heat import ROOT, REF, RADIUS, PUBLISHED, check_profile, digest, write_json

PAPER = ROOT.parents[3] / "doc/paper_Jung_2025"
# Page-point crop rectangles include labels. Origins locate the tick groups only.
PANELS = {
    "b": dict(crop=(323, 52, 528, 213), origin=(355, 182.5), limits=(900, 1000)),
    "c": dict(crop=(73, 221, 272, 383), origin=(101, 352), limits=(0, 0.05)),
}
COLORS = {"baseline": "rgb(0%,0%,0%)", "zero_porosity": "rgb(100%,0%,0%)"}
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
    x0, y0 = PANELS[panel]["origin"]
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
    if len(xt) != 6 or len(yt) != 6:
        raise ValueError(f"Unrecognized tick layout in Fig. 5{panel}: {xt}, {yt}")
    for ticks in (xt, yt):
        if np.max(np.abs(ticks - np.linspace(ticks[0], ticks[-1], 6))) > .01:
            raise ValueError("Nonuniform ticks in the SVG")
    v0, v1 = PANELS[panel]["limits"]
    return dict(u_ticks=np.linspace(0, 1, 6).tolist(), x_pt=xt.tolist(),
                ordinate_ticks=np.linspace(v0, v1, 6).tolist(), y_pt=yt.tolist(),
                units="K" if panel == "b" else "W/(mm K)")


def extract(paths, panel, case, axes, parents, clips):
    xt, yt = axes["x_pt"], axes["y_pt"]
    v0, v1 = PANELS[panel]["limits"]
    matches = [(e, s, loc, p) for e, s, loc, p in paths
               if s.get("stroke") == COLORS[case] and len(p) > 20
               and abs(p[0, 0] - xt[0]) < .01 and abs(p[-1, 0] - xt[-1]) < .3
               and yt[-1] <= p[0, 1] <= yt[0]]
    if len(matches) != 1:
        raise ValueError(f"Found {len(matches)} paths for panel {panel}, {case}")
    e, style, local, page = matches[0]
    clip = parents[e].attrib["clip-path"][5:-1]
    if ("stroke-dasharray" in style) != (case == "zero_porosity"):
        raise ValueError("Unexpected dash pattern")
    u_raw = (page[:, 0] - xt[0]) / (xt[-1] - xt[0])
    u = u_raw.copy()
    if abs(u[0]) > 1e-6:
        raise ValueError("Path does not start on the axis")
    u[0] = 0.0  # remove only matrix roundoff at the shared center tick
    y = v0 + (v1-v0) * (page[:, 1]-yt[0]) / (yt[-1]-yt[0])
    check_profile(u, y)
    visible = (y >= v0) & (y <= v1)
    border = None
    if not visible.all():
        if (panel, case) != ("c", "zero_porosity") or np.count_nonzero(np.diff(visible)) != 1:
            raise ValueError("Unexpected clipped section")
        j = int(visible.sum())
        border = float(np.interp(v1, y[j-1:j+1], u[j-1:j+1]))
    elif (panel, case) == ("c", "zero_porosity"):
        raise ValueError("The red conductivity continuation was not retained")
    data = np.column_stack((local, page, u_raw, u, u*RADIUS, visible.astype(int), y))
    columns = "local_x,local_y,page_x_pt,page_y_pt,u_raw,u,r_m,visible,"
    if panel == "c":
        columns += "k_W_mm_K,k_W_m_K"
        data = np.column_stack((data, 1000*y))
    else:
        columns += "T_K"
    path = REF / f"fig5{panel}_{case}.csv"
    np.savetxt(path, data, delimiter=",", header=columns, comments="", fmt="%.16g")
    print(path.name, len(u), "vertices,", int(visible.sum()), "in frame,",
          f"u_end={u[-1]:.9f}, first={y[0]:.8g}, last={y[-1]:.8g}, crossing={border}")
    return path.stem, dict(csv_sha256=digest(path), transform=e.get("transform"),
        stroke=style["stroke"], dash=style.get("stroke-dasharray", "solid"),
        width_local=float(style["stroke-width"]), svg_clip_id=clip, svg_clip_path=clips[clip],
        vertices=len(u), visible=int(visible.sum()), u_last=float(u[-1]),
        upper_clip_crossing_u=border, center=float(y[0]), last=float(y[-1]))


def main():
    REF.mkdir(exist_ok=True)
    svg = REF / "jung_fig5_page.svg"
    cmd = ["pdftocairo", "-f", "7", "-l", "7"]
    subprocess.run(cmd + ["-svg", str(PAPER), str(svg)], check=True)
    root = ET.parse(svg).getroot()
    parents = {child: p for p in root.iter() for child in p}
    clips = {e.get("id"): e[0].get("d") for e in root.iter() if e.tag.endswith("}clipPath")}
    paths = list(lines(root))
    # Poppler fits the SVG to the whole-point page width. PNG uses native PDF points.
    width = float(root.get("width").removesuffix("pt"))
    scale = DPI/72 * np.ceil(width)/width
    report = dict(paper="Jung et al., Annals of Nuclear Energy 224 (2025) 111679",
        doi="10.1016/j.anucene.2025.111679", pdf_page=7, pdf_sha256=digest(PAPER),
        svg_sha256=digest(svg), renderer=subprocess.run(["pdftocairo", "-v"],
            capture_output=True, text=True, check=True).stderr.splitlines()[0],
        coordinates="Cairo page points, origin upper left, y downward. Original local x,y and matrix retained.",
        method="First/last labeled ticks define both scales. Linear between vertices. u[0] snapped within 1e-6.",
        selection="Long solid black / dashed red centerlines by calibrated panel and color. Short legends excluded.",
        exclusions="No PIE in these panels. Other porosities excluded. Underlying paths resolve overlaps and dash gaps.",
        visibility="Centerline inside the calibrated axes. Crossing interpolated at 0.050 W/(mm K). Hidden vertices retained.",
        reading="SVG coordinates quantized to about 1/256 point. Stroke widths are visual scales, not statistical errors.",
        conditions=dict(radius_m=RADIUS, source="PDF p. 5, Sec. 3 and Eqs. (25),(36)"),
        panels={}, paths={})
    for panel, spec in PANELS.items():
        axes = calibrate(paths, panel)
        left, top, right, bottom = np.rint(np.array(spec["crop"]) * scale).astype(int)
        png = REF / f"jung_fig5{panel}"
        subprocess.run(cmd + ["-png", "-singlefile", "-r", str(DPI), "-x", str(left),
            "-y", str(top), "-W", str(right-left), "-H", str(bottom-top), str(PAPER), str(png)],
            check=True)
        axes.update(crop_origin_px=[int(left), int(top)], px_per_svg_pt=float(scale), dpi=DPI)
        report["panels"][panel] = axes
        for case in PUBLISHED:
            name, record = extract(paths, panel, case, axes, parents, clips)
            report["paths"][name] = record
    write_json(REF / "fig5_digitization.json", report)


if __name__ == "__main__":
    main()
