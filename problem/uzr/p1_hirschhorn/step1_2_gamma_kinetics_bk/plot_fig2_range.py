"""Compare Li Table 2 at c=0 with the full Fig. 2a and Fig. 2c curves.

The paper axes run from 10000/T = 6.5 to 10, about 1000 K to 1538 K.
Only the black assessed curves are read from the stored page SVG. Red
experimental symbols are not included. The markers are separate PALM
evaluations of step1_2.i at c=0; they are not taken from the Python curve.
"""

import csv
import math
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib.pyplot as plt

from gamma_mobilities import tracer_diffusivities

ROOT = Path(__file__).resolve().parent
SVG = ROOT / "reference" / "li_2010_page3.svg"
NUMBER = r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?"
# Integer temperatures spanning the black curves, which run from 1000 K to 1500 K.
CHECK_TEMPERATURES = (1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0)
# Same frame calibration as digitize.py: species, panel, PDF bounds, log10(D) bounds.
PANELS = (
    ("U", "2a", 369.66406228, 514.37890592, 182.82031206, 327.53121554, -10.8, -12.8),
    ("Zr", "2c", 369.14062503, 513.85156221, 549.35546923, 694.06637282, -13.0, -14.4),
)
X_MIN, X_MAX = 6.5, 10.0


def black_curves():
    paths = []
    for element in ET.parse(SVG).getroot().iter():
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
            raise ValueError("Expected an SVG polyline")
        a, b, c, d, tx, ty = map(float, re.findall(NUMBER, element.get("transform", "")))
        paths.append([(a * x + c * y + tx, b * x + d * y + ty) for x, y in zip(raw[::2], raw[1::2])])
    curves = {}
    for species, panel, left, right, top, bottom, log_top, log_bottom in PANELS:
        selected = [points for points in paths
                    if all(left <= px <= right and top <= py <= bottom for px, py in points)]
        if not selected:
            raise ValueError(f"No black curve found in Fig. {panel}")
        samples = []
        for points in selected:
            for px, py in points:
                inv_t = X_MIN + (px - left) / (right - left) * (X_MAX - X_MIN)
                log_d = log_top + (py - top) / (bottom - top) * (log_bottom - log_top)
                samples.append((inv_t, 10000.0 / inv_t, log_d))
        samples.sort()
        unique = []
        for sample in samples:
            if unique and abs(sample[0] - unique[-1][0]) < 1e-9:
                continue
            unique.append(sample)
        samples = unique
        curves[panel] = dict(species=species, samples=samples,
                             ylim=(log_bottom, log_top))
    return curves


def model_log(species, temperature):
    d_u, d_zr = tracer_diffusivities(0.0, temperature)
    return math.log10(d_u if species == "U" else d_zr)


def paper_log_at(samples, inv_t):
    """Linearly interpolate one digitized black curve at 10000/T."""
    if samples[0][0] - 1e-4 <= inv_t < samples[0][0]:
        inv_t = samples[0][0]
    elif samples[-1][0] < inv_t <= samples[-1][0] + 1e-4:
        inv_t = samples[-1][0]
    if inv_t < samples[0][0] or inv_t > samples[-1][0]:
        raise ValueError(f"10000/T = {inv_t} is outside the digitized curve")
    for left, right in zip(samples, samples[1:]):
        if left[0] <= inv_t <= right[0]:
            if right[0] == left[0]:
                return left[2]
            weight = (inv_t - left[0]) / (right[0] - left[0])
            return left[2] + weight * (right[2] - left[2])
    return samples[-1][2]


def palm_checks(output):
    """Evaluate step1_2.i at c=0 for every checkpoint temperature."""
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "moose":
        raise SystemExit("Run with: conda run --no-capture-output -n moose python -B plot_fig2_range.py")
    executable = ROOT.parents[3] / "palm-opt"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    rows = []
    for temperature in CHECK_TEMPERATURES:
        label = f"{temperature:.0f}"
        base = f"results/check_T{label}"
        command = [str(executable), "-i", "step1_2.i", "c_gamma_value=0",
                   f"T_value={temperature}", f"Outputs/file_base={base}", "--color", "off"]
        with (output / f"check_T{label}.log").open("w") as log:
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=log,
                                    stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"PALM failed at {label} K: inspect results/check_T{label}.log")
        with (ROOT / f"{base}_values_0000.csv").open() as handle:
            values = list(csv.DictReader(handle))
        if len(values) != 1 or float(values[0]["c_gamma"]) != 0:
            raise SystemExit(f"Expected one pure-U sample at {label} K")
        sample = values[0]
        rows.append(dict(T_K=temperature, inv_T_1e4=10000.0 / temperature,
                         D_U_star_gamma=float(sample["D_U_star_gamma"]),
                         D_Zr_star_gamma=float(sample["D_Zr_star_gamma"]),
                         log10_D_U=math.log10(float(sample["D_U_star_gamma"])),
                         log10_D_Zr=math.log10(float(sample["D_Zr_star_gamma"]))))
        print(f"PALM c=0, T={label} K: log10(D_U*)={rows[-1]['log10_D_U']:.6f}, "
              f"log10(D_Zr*)={rows[-1]['log10_D_Zr']:.6f}", flush=True)
    with (output / "palm_checkpoints.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main():
    output = ROOT / "results"
    output.mkdir(exist_ok=True)
    curves = black_curves()
    checks = palm_checks(output)
    rows = []
    figure, axes = plt.subplots(2, 2, figsize=(9.2, 6.4), sharex="col",
                                gridspec_kw={"height_ratios": (2.4, 1.0)})
    for column, panel in enumerate(("2a", "2c")):
        curve = curves[panel]
        species = curve["species"]
        paper = curve["samples"]
        inv_t = [item[0] for item in paper]
        temperature = [item[1] for item in paper]
        paper_log = [item[2] for item in paper]
        model = [model_log(species, value) for value in temperature]
        error = [calculated - published for calculated, published in zip(model, paper_log)]
        for values in zip(inv_t, temperature, paper_log, model, error):
            rows.append(dict(figure=panel, species=species, c_gamma=0,
                             inv_T_1e4=values[0], T_K=values[1],
                             log10_D_paper=values[2], log10_D_model=values[3],
                             error_decade=values[4]))
        maximum = max(abs(value) for value in error)
        print(f"Fig. {panel}, {species} in bcc U: {len(error)} curve points, "
              f"max |error| {maximum:.5f} decade, "
              f"at 1100 K {model_log(species, 1100):.6f}", flush=True)
        ax, residual = axes[0, column], axes[1, column]
        key = "log10_D_U" if species == "U" else "log10_D_Zr"
        check_x = [row["inv_T_1e4"] for row in checks]
        check_y = [row[key] for row in checks]
        check_error = [value - paper_log_at(paper, position)
                       for value, position in zip(check_y, check_x)]
        ax.plot(inv_t, paper_log, color="black", lw=2.0, label="Li Fig. 2 black curve")
        ax.plot(inv_t, model, color="tab:red", lw=1.4, ls="--", label="Table 2, c=0")
        ax.plot(check_x, check_y, "o", color="tab:blue", ms=6, zorder=5,
                label="PALM check, c=0")
        for row, y_value in zip(checks, check_y):
            if row["inv_T_1e4"] < 7.0:
                offset, align = (8, -9), "left"
            elif row["inv_T_1e4"] > 9.6:
                offset, align = (-6, 8), "right"
            else:
                offset, align = (0, 7), "center"
            ax.annotate(f"{row['T_K']:.0f} K", (row["inv_T_1e4"], y_value),
                        textcoords="offset points", xytext=offset, ha=align,
                        fontsize=7, color="tab:blue", clip_on=False)
        ax.set_xlim(X_MIN, X_MAX)
        ax.set_ylim(*curve["ylim"])
        ax.set_title(f"Fig. {panel}: {species} tracer diffusivity in bcc U")
        ax.set_ylabel(r"$\log_{10}(D^*/(\mathrm{m^2/s}))$")
        ax.legend(fontsize=8, loc="best")
        residual.axhline(0.0, color="black", lw=0.8)
        residual.axhspan(-0.02, 0.02, color="0.85", label="0.02 decade reading band")
        residual.plot(inv_t, error, color="tab:red", lw=1.2)
        residual.plot(check_x, check_error, "o", color="tab:blue", ms=6, zorder=5)
        residual.set_ylim(-0.05, 0.05)
        residual.set_xlabel(r"$10000/T$ (K$^{-1}$)")
        residual.set_ylabel("model − paper\n(decade)")
        if column == 0:
            residual.legend(fontsize=8, loc="best")
    figure.tight_layout()
    figure.savefig(output / "fig2_range_comparison.png", dpi=160)
    with (output / "fig2_range_comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {output / 'fig2_range_comparison.png'}")


if __name__ == "__main__":
    main()
