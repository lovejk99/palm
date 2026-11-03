"""Extract Fig. 7 composition curves from Hirschhorn 2020's embedded image.

Reference extraction is independent of PALM predictions. The source JPEG is
extracted losslessly from the page-9 SVG made by pdftocairo; no screenshot scaling.
"""

import base64
import csv
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    reference = ROOT / "reference"
    source = reference / "fig7_page9.svg"
    if not source.exists():
        subprocess.run(["pdftocairo", "-f", "9", "-l", "9", "-svg",
                        str(ROOT.parents[3] / "doc/paper_Hirschhorn_2020"), str(source)],
                       check=True)
    images = [item for item in ET.parse(source).getroot().iter()
              if item.tag.endswith("image") and item.get("width") == "891"]
    assert len(images) == 1
    url = images[0].get("{http://www.w3.org/1999/xlink}href")
    image_path = reference / "fig7_composition_source.jpg"
    image_path.write_bytes(base64.b64decode(url.split(",", 1)[1]))
    rgb = np.asarray(Image.open(image_path)).astype(float)
    assert rgb.shape == (1801, 891, 3)
    # Tick centers measured in the original 891 x 1801 raster (pixel coordinates).
    pixel_x = [196.5, 344.5, 493.5, 642.5, 792.0]
    x_fit = np.polyfit(pixel_x, [100, 200, 300, 400, 500], 1)
    pixel_y = [34.0, 138.5, 241.5, 346.0, 449.0]
    c_fit = np.polyfit(pixel_y, [0.20, 0.15, 0.10, 0.05, 0.0], 1)
    red, green, blue = rgb[:, :, 0], rgb[:, :, 1], rgb[:, :, 2]
    masks = dict(current_work=(red > green+45) & (red > blue+45),
                 dictra_gamma=(blue > red+30) & (blue > green+15) & (green > red+5))
    figure, ax = plt.subplots(figsize=(9, 5))
    ax.imshow(rgb.astype(np.uint8))
    extracted = {}
    rejected = []
    for name, mask in masks.items():
        pixels = []
        for column in range(124, 866):
            selected = np.flatnonzero(mask[20:460, column])+20
            if selected.size:
                pixels.append((column, float(np.median(selected))))
        pixels = np.asarray(pixels)
        # JPEG ringing can create an isolated false-color column. Reject only
        # a >4-pixel spike outside BOTH adjacent columns; retain steep monotone
        # interface segments and preserve the rejected coordinates for review.
        keep = np.ones(len(pixels), dtype=bool)
        for i in range(1, len(pixels)-1):
            previous, current, following = pixels[i-1:i+2]
            if current[0]-previous[0] == 1 and following[0]-current[0] == 1:
                if (current[1] < min(previous[1], following[1])-4
                        or current[1] > max(previous[1], following[1])+4):
                    keep[i] = False
                    rejected.append((name, *current, "isolated_false_color_spike"))
        pixels = pixels[keep]
        curve = np.column_stack((np.polyval(x_fit, pixels[:, 0]),
                                 np.polyval(c_fit, pixels[:, 1])))
        extracted[name] = curve
        with (reference / f"fig7_{name}.csv").open("w", newline="") as handle:
            handle.write("# Hirschhorn 2020 Fig. 7 top panel, PDF page 9.\n")
            handle.write("# Independent raster digitization; estimated reading uncertainty 2 um, 0.001 atom fraction.\n")
            writer = csv.writer(handle)
            writer.writerow(["x_um", "c_Zr", "pixel_x", "pixel_y"])
            writer.writerows(np.column_stack((curve, pixels)))
        ax.plot(pixels[:, 0], pixels[:, 1], ".", ms=1, label=name)
    ax.set(xlim=(110, 875), ylim=(475, 0))
    ax.legend()
    figure.tight_layout()
    figure.savefig(reference / "digitization_overlay.png", dpi=180)
    plt.close(figure)
    with (reference / "fig7_pixel_rejections.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["curve", "pixel_x", "pixel_y", "reason"])
        writer.writerows(rejected)
    curve = extracted["dictra_gamma"]
    rows = []
    for target in (0.08, 0.12, 0.16):
        crossings = np.flatnonzero((curve[:-1, 1] < target) & (curve[1:, 1] >= target))
        assert len(crossings) == 1, (target, crossings)
        index = crossings[0]
        position = np.interp(target, curve[index:index+2, 1], curve[index:index+2, 0])
        rows.append((target, position, 10.0))
    with (reference / "fig7_dictra_targets.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["c_Zr", "paper_x_um", "tolerance_um"])
        writer.writerows(rows)
    print("Fig. 7 DICTRA-gamma crossings (c_Zr, x_um, tolerance_um):", rows)


if __name__ == "__main__":
    main()
