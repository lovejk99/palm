"""Step 2.3 figures from stored reference and analysis tables only."""
import argparse
import json
import os
from pathlib import Path

os.environ["MPLCONFIGDIR"] = str(Path(__file__).resolve().parents[1]/".cache/matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from comparison import PANELS, reference
from heat import CONSTANTS, MESHES, OUT, REF, directory, read
from matplotlib.lines import Line2D

BLUE, RED, TEAL, INK, GOLD = "#134c77", "#c43829", "#008577", "#162837", "#ac6904"
XLABEL = r"Normalized radius  $r/R$"
LABELS = ["Zr atom fraction", "Temperature  [K]", "Conductivity  [W/(m K)]", "Gamma phase fraction"]
plt.rcParams.update({"font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
    "axes.labelpad": 5, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#8094a2",
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 2, "pdf.fonttype": 42})


def save(fig, name):
    for suffix in ("png", "pdf"):
        fig.savefig(OUT/f"{name}.{suffix}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def axis(ax, ylabel, title=None):
    if title:
        ax.set_title(title, loc="left", pad=9)
    ax.set(xlim=(0, 1), xlabel=XLABEL, ylabel=ylabel)
    ax.grid(color="#e3e9ef", lw=.7)


COLORS = {"dense":"#bb3036", "p10":"#225da1", "p20":"#00805d", "p30":"#d27600",
          "phase":"#734ca0"}
NAMES = dict(zip(COLORS, ["0%", "10%", "20%", "30%", "Phase-dependent"]))
DASH = (0, (3.5, 2.4))


def overlay():
    info = json.loads((REF/"fig5_digitization.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    for ax, (panel, meta) in zip(axes.flat, info["panels"].items()):
        ax.imshow(plt.imread(REF/f"jung_fig{panel}.png"))
        dx, dy = np.array(meta["crop_origin_px"])-meta["png_frame_offset_px"]
        scale = meta["px_per_svg_pt"]
        for name in info["paths"]:
            if not name.startswith("fig"+panel):
                continue
            a = reference(name)
            pie = name.endswith("pie")
            if not pie:
                a = a[a["visible"] == 1]
            x, y = a["page_x_pt"]*scale-dx, a["page_y_pt"]*scale-dy
            ax.scatter(x, y, marker="s" if pie else "o", s=12, facecolor="none",
                       edgecolor="#b145b4" if pie else "#009fb5", lw=.7)
        ax.set_axis_off()
    fig.suptitle("Jung et al. (2025)    /    Fig. 5    •    Constant-porosity vertices and PIE squares",
                 size=14, weight="bold")
    fig.subplots_adjust(top=.94, bottom=.01, left=.01, right=.99, wspace=.02, hspace=.03)
    fig.savefig(REF/"fig5_digitization_overlay.png", dpi=185, bbox_inches="tight")
    plt.close(fig)


def layout(title, handles, rows=2):
    fig, axes = plt.subplots(rows, 2, figsize=(12.6, 8.6 if rows == 2 else 5.0), squeeze=False)
    fig.subplots_adjust(top=.84 if rows == 2 else .73, bottom=.08 if rows == 2 else .14,
                        left=.071, right=.98, hspace=.37, wspace=.20)
    fig.suptitle(title, weight="bold", fontsize=15, y=.985)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .945 if rows == 2 else .91),
               ncol=len(handles), fontsize=10, handlelength=2.7, columnspacing=1.9)
    return fig, axes.flat


def swatches(cases):
    return [Line2D([], [], color=COLORS[c], lw=2.5, label=NAMES[c]) for c in cases]


def constant_comparison(mesh, single=None):
    base = directory(single or "phase", mesh)
    cases = CONSTANTS if single is None else [single]
    colors = swatches(cases) if single is None else []
    handles = colors+[Line2D([], [], color=INK if colors else BLUE, label="PALM"),
                      Line2D([], [], color=INK if colors else RED, ls=DASH, label="Jung, Fig. 5"),
                      Line2D([], [], color="#83939f", ls="", marker="s", ms=4, label="PIE")]
    desc = "Constant porosity" if single is None else NAMES[single]+" porosity"
    title = f"DP-81    /    {desc} at 3.6 at.% burnup    •    {MESHES[mesh][0]:,} elements"
    fig, axes = layout(title, handles)
    points = read(directory(cases[0], mesh)/"pie_comparison.csv")
    axes[0].scatter(points["u"], points["experimental"], s=10, marker="s", color="#8496a4",
                    alpha=.56, zorder=1)
    for ax, (field, panel), label in zip(axes, PANELS.items(), LABELS):
        axis(ax, label, f"Fig. {panel}    {label.split('  ')[0]}")
        for case in cases:
            folder = directory(case, mesh)
            data = read(folder/"final_profile.csv")
            p = read(folder/f"fig{panel}_comparison.csv")
            if panel == "5c" and case == "dense":
                ax.axvspan(p["u"][-1], 1, color="#e6ebef", lw=0)
            ax.plot(data["u"], data[field], color=COLORS[case] if colors else BLUE, lw=1.7)
            ax.plot(p["u"], p["source"], color=COLORS[case] if colors else RED, lw=1.8, ls=DASH)
    save(fig, base/"comparison")


def changes(refinement=False):
    if refinement:
        title = "DP-81    /    Paired refinement    •    2,000 minus 1,000 elements"
        handles = swatches(COLORS)
        name = "refinement_comparison"
    else:
        title = "DP-81    /    Dry phase-dependent porosity at 3.6 at.% burnup"
        handles = swatches(["phase", "dense"])
        handles[1].set_label("Dense control")
        name = "phase_comparison"
    fig, axes = layout(title, handles)
    for ax, field, label in zip(axes, PANELS, LABELS):
        axis(ax, ("Δ " if refinement else "") + label, label.split("  ")[0])
        for case in COLORS if refinement else ("dense", "phase"):
            filename = "refinement_comparison.csv" if refinement else "final_profile.csv"
            d = read(directory(case)/filename)
            ax.plot(d["u"], d[field], color=COLORS[case], lw=1.5 if refinement else 2)
        if refinement:
            ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3))
    save(fig, name)


def heat_verification():
    handles = swatches(CONSTANTS)+[Line2D([], [], color=INK, label="1,000 elements"),
                                   Line2D([], [], color=INK, ls=DASH, label="2,000 elements")]
    handles[0].set_label("0% and fresh phase case")
    fig, (a, b) = layout("DP-81    /    Fresh heat equilibrium at 24 kW/m", handles, 1)
    axis(a, LABELS[1], "A    Radial temperature")
    axis(b, "PALM − integral  [mK]", "B    Difference from the independent solution")
    for case in CONSTANTS:
        for mesh in MESHES:
            d = read(directory(case, mesh)/"heat_checks/fresh_comparison.csv")
            style = dict(color=COLORS[case], lw=1.55, ls="-" if mesh == "main" else DASH)
            a.plot(d["u"], d["PALM_K"], **style)
            b.plot(d["u"], 1000*d["difference_K"], **style)
    save(fig, "heat_checks/comparison")


def fixed_state():
    handles = swatches(CONSTANTS)+[Line2D([], [], color=INK, label="Dry equation"),
                                   Line2D([], [], color=INK, ls=DASH, label="Using Fig. 5c")]
    fig, (a, b) = layout("DP-81    /    Conductivity and heat flow at the published states", handles, 1)
    axis(a, LABELS[2], "A    Conductivity at the paper’s Zr fraction and T")
    axis(b, "Calculated − Fig. 5b  [K]", "B    Temperature difference on the visible interval")
    for case in CONSTANTS:
        d = read(directory(case)/"fixed_state_comparison.csv")
        for key, src, scale, ax in (("dry_W_m_K", "fig5c_W_m_K", 0, a),
                                    ("fixed_c_T_K", "prescribed_k_T_K", d["T_K"], b)):
            ax.plot(d["u"], d[key]-scale, color=COLORS[case], lw=1.8)
            ax.plot(d["u"], d[src]-scale, color=COLORS[case], lw=1.7, ls=DASH)
    save(fig, "fixed_state_comparison")


def evolution():
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    fig.suptitle("DP-81    /    Phase-dependent porosity without sodium", size=15, weight="bold")
    runs = read(OUT/"burnup_profiles.csv")
    hist = read(OUT/"porosity_history.csv")
    thermal = read(OUT/"thermal_history.csv")
    axis(a, "Porosity  [%]", "A    Local porosity")
    axis(c, r"Conductivity ratio  $k/k_0$", "C    Reduction at the same temperature and composition")
    for value, color in zip(np.unique(runs["burnup"]), ("#7e8b96", TEAL, GOLD, COLORS["phase"])):
        p = runs[runs["burnup"] == value]
        a.plot(p["u"], p["P"]*100, color=color, label=f"{100*value:g} at.%")
        c.plot(p["u"], p["k_over_k0"], color=color)
        c.plot(p["u"][::50], p["imposed_ratio"][::50], ls="", marker="o", ms=4.5,
               mec=color, mfc="white")
    a.legend(loc="lower left", bbox_to_anchor=(.02, .11), ncol=2)
    c.text(.035, .85, r"Circles   $(1-P)^{1.5}$", transform=c.transAxes)
    for ax, name, label in [(b, "B    Ramp and subsequent evolution", "Porosity  [%]"),
                            (d, "D    Center temperature", "Temperature  [K]")]:
        axis(ax, label, name)
        ax.set(xlim=(0, 3.6), xlabel="Burnup  [at.%]", xticks=[0, .5, 1, 1.5, 2, 2.5, 3, 3.6])
        ax.axvspan(0, 1., color="#eaf1f7", lw=0)
        ax.axvline(1., color="#788a9a", ls=":", lw=1.2)
    for key, label, color in [("center_P", "Center", COLORS["phase"]),
                              ("mean_porosity", "Area mean", BLUE), ("surface_P", "Surface", TEAL)]:
        b.plot(100*hist["burnup"], hist[key]*100, label=label, color=color)
    b.legend(loc="lower right")
    d.plot(100*thermal["burnup"], thermal["center_T_K"], color=COLORS["phase"])
    d.text(.15, .13, "Ramp active", transform=d.transAxes)
    save(fig, "porosity_history")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-only", action="store_true")
    parser.add_argument("--main-only", action="store_true",
                        help="Omit comparisons requiring the refined coupled solution")
    args = parser.parse_args()
    overlay()
    if args.reference_only:
        return
    constant_comparison("main")
    for case in CONSTANTS:
        constant_comparison("main", case)
    changes()
    evolution()
    heat_verification()
    fixed_state()
    if not args.main_only:
        constant_comparison("refinement")
        changes(refinement=True)


if __name__ == "__main__":
    main()
