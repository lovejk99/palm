"""Read Li Fig. 5b vector artwork, independently of the material equations.

Source: doc/paper_Li_2010, PDF page 5 / journal page 224.
Run pdftocairo -f 5 -l 5 -svg on that PDF to obtain reference/li_fig5_page.svg.
The figure axes are distance * 10^4 (m), -8 to 8, and mole fraction of U, 0 to 0.9.
Only complete experimental symbols are used; clipped low-tail symbols are omitted.
"""

import csv
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NUMBER = r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?"
# PDF-point coordinates of the plotted axes, read from the SVG frame paths.
LEFT, RIGHT = 95.46875, 243.60546875
TOP, BOTTOM = 553.640625, 701.78125


def convert(points):
    points = np.asarray(points)
    return np.column_stack((
        -800 + 1600*(points[:, 0]-LEFT)/(RIGHT-LEFT),
        0.9*(BOTTOM-points[:, 1])/(BOTTOM-TOP),
    ))


def write(path, rows, header, lineterminator="\r\n"):
    with path.open("w", newline="") as handle:
        handle.write("# Li 2010 Fig. 5b, PDF page 5; vector-art digitization.\n")
        handle.write("# x_um: micrometres relative to the figure's zero; x_U: U mole fraction.\n")
        handle.write("# Estimated reading uncertainty: 10 um in x, 0.01 in x_U; not experimental error bars.\n")
        handle.write(f"# Axis bounds (PDF pt): left={LEFT}, right={RIGHT}, top={TOP}, bottom={BOTTOM}.\n")
        writer = csv.writer(handle, lineterminator=lineterminator)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    root = ET.parse(ROOT / "reference/li_fig5_page.svg").getroot()
    symbols, curves = [], []
    for element in root.iter():
        style = element.get("style", "")
        if not element.tag.endswith("path") or "stroke-width" not in style:
            continue
        raw = np.array([float(s) for s in re.findall(NUMBER, element.get("d", ""))])
        raw = raw.reshape(-1, 2)
        xx, yx, xy, yy, tx, ty = map(float, re.findall(NUMBER, element.get("transform", "")))
        points = raw @ np.array([[xx, yx], [xy, yy]]) + [tx, ty]
        low, high = points.min(axis=0), points.max(axis=0)
        if low[0] < 90 or high[0] > 248 or low[1] < 550 or high[1] > 707:
            continue
        if "stroke:rgb(68.234253%,7.450867%,10.195923%)" in style and len(points) == 10:
            center = (low+high)/2
            if 184 < center[0] < 188 and 641 < center[1] < 646:
                continue  # The red legend symbol, not a measurement.
            symbols.append(center)
        if ("stroke:rgb(7.058716%,7.058716%,6.666565%)" in style
                and "stroke-width:1.2;" in style and len(points) > 100):
            curves.append(points)
    assert len(curves) == 1 and len(symbols) >= 20
    symbols = np.asarray(sorted(symbols, key=lambda point: point[0]))
    data = convert(symbols)
    curve = convert(curves[0])
    curve = curve[np.argsort(curve[:, 0])]
    write(ROOT / "reference/muller_fig5b.csv", np.column_stack((data, symbols)),
          ("x_um", "x_U", "pdf_x_pt", "pdf_y_pt"))
    write(ROOT / "reference/li_fig5b_curve.csv", curve, ("x_um", "x_U"))
    # Interpolate only the two experimental symbols bracketing each target.
    # No smoothing, fitting, or horizontal alignment to the computed profile.
    key = []
    for target in (0.1, 0.5, 0.8):
        crossings = np.flatnonzero((data[:-1, 1] <= target) & (data[1:, 1] > target))
        assert len(crossings) == 1
        i = crossings[0]
        x = np.interp(target, data[i:i+2, 1], data[i:i+2, 0])
        # A source reading is not a model-acceptance criterion. The former
        # 25%-of-position / 10-um rules had no experimental justification.
        key.append((target, x, 10.0))
        print(f"Muller: x_U={target}: x={x:.3f} um")
    write(ROOT / "reference/key_positions.csv", key,
          ("x_U", "paper_x_um", "reading_uncertainty_um"), lineterminator="\n")
    print(f"Digitized {len(data)} complete experimental symbols and {len(curve)} curve vertices")


if __name__ == "__main__":
    main()
