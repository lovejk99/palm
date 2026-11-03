"""Reproduce the two Li Fig. 2 curve readings without using mobility equations.

Source: doc/paper_Li_2010, PDF page 3 / journal page 222. Axis calibrations
are read from the frame paths of the SVG produced by pdftocairo. Only the
black assessed curves are sampled; red experimental symbols are excluded.
"""

import csv
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
NUMBER = r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?"
# Species, panel, left/right/top/bottom (PDF pt), top/bottom log10(D in m^2/s).
PANELS = (
    ("U", "2a", 369.66406228, 514.37890592, 182.82031206, 327.53121554, -10.8, -12.8),
    ("Zr", "2c", 369.14062503, 513.85156221, 549.35546923, 694.06637282, -13.0, -14.4),
)


def main():
    reference = ROOT / "reference"
    reference.mkdir(exist_ok=True)
    svg = reference / "li_2010_page3.svg"
    subprocess.run(["pdftocairo", "-f", "3", "-l", "3", "-svg",
                    str(ROOT.parents[3] / "doc/paper_Li_2010"), str(svg)], check=True)
    paths = []
    for element in ET.parse(svg).getroot().iter():
        style = element.get("style", "")
        if ("stroke-width:0.8;" not in style
                or "stroke:rgb(8.64563%,8.486938%,8.253479%)" not in style):
            continue
        path = element.get("d", "")
        raw = list(map(float, re.findall(NUMBER, path)))
        if len(raw) < 60:
            continue
        commands = set(re.findall("[A-Za-z]", re.sub(NUMBER, "", path)))
        if commands - {"M", "L"} or len(raw) % 2:
            raise ValueError("Expected an SVG polyline; inspect the source artwork")
        a, b, c, d, tx, ty = map(float, re.findall(NUMBER, element.get("transform", "")))
        paths.append([(a*x+c*y+tx, b*x+d*y+ty) for x, y in zip(raw[::2], raw[1::2])])

    rows = []
    for species, panel, left, right, top, bottom, log_top, log_bottom in PANELS:
        x = left+(10000/1100-6.5)/(10-6.5)*(right-left)
        hits = []
        for points in paths:
            if not all(left <= px <= right and top <= py <= bottom for px, py in points):
                continue
            for (x0, y0), (x1, y1) in zip(points, points[1:]):
                if min(x0, x1) <= x <= max(x0, x1) and x0 != x1:
                    hits.append(y0+(x-x0)/(x1-x0)*(y1-y0))
        if len(hits) != 1:
            raise ValueError(f"Expected one curve intersection in Fig. {panel}, got {len(hits)}")
        y = hits[0]
        log_d = log_top+(y-top)/(bottom-top)*(log_bottom-log_top)
        rows.append(dict(
            species=species, figure=panel, T_K=1100, c_gamma=0,
            log10_D_paper=log_d, D_paper_m2_s=10**log_d, reading_uncertainty_decade=0.02,
            x_axis_left_pt=left, x_axis_right_pt=right, y_axis_top_pt=top,
            y_axis_bottom_pt=bottom, log10_D_top=log_top, log10_D_bottom=log_bottom,
            sample_x_pt=x, sample_y_pt=y,
        ))
        print(f"Fig. {panel}, {species}: log10(D*) = {log_d:.12f}, D* = {10**log_d:.9e} m^2/s")
    with (reference / "li_fig2_1100K.csv").open("w", newline="") as handle:
        handle.write("# Li 2010 Fig. 2a,c; PDF page 3 / journal page 222.\n")
        handle.write("# Black assessed curves, not experimental symbols; regenerate with python -B digitize.py.\n")
        handle.write("# x axis: 10000/T, 6.5 to 10; y axis: log10(D / (m^2/s)); coordinates in PDF pt.\n")
        handle.write("# Reading uncertainty: 0.02 decade (estimated); acceptance: 0.1 decade.\n")
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
