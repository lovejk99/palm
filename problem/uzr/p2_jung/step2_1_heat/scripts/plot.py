"""Plot saved Step 2.1 tables. No extraction, solver execution or numerical analysis."""
import argparse
import json
import os
from pathlib import Path

os.environ["MPLCONFIGDIR"] = str(Path(__file__).resolve().parents[1] / ".cache/matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from heat import CASES, REF, OUT, PUBLISHED, folder, read, source

NAMES = dict(baseline="Baseline", zero_porosity="Zero porosity", constant="Constant k")
COLORS = dict(baseline="#163956", zero_porosity="#c53e26", constant="#217958")
MARKERS = dict(baseline="o", zero_porosity="s")
AMBER = "#986007"
INK = "#162837"
X = r"Normalized radius  $r/R$"
plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 12,
    "axes.titleweight": "bold", "axes.titlepad": 10, "axes.labelpad": 5,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#8395a3",
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 2,
    "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42})


def save(fig, name):
    for extension in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{extension}", dpi=190, bbox_inches="tight")
    plt.close(fig)


def axes_style(ax, title, ylabel, xlim=(0, 1)):
    ax.set_title(title, loc="left")
    ax.set(ylabel=ylabel, xlabel=X, xlim=xlim)
    ax.grid(color="#e4e9ed", lw=.7)


def overlay():
    info = json.loads((REF / "fig5_digitization.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.35))
    for ax, panel in zip(axes, "bc"):
        meta = info["panels"][panel]
        dx, dy = meta["crop_origin_px"]
        scale = meta["px_per_svg_pt"]
        ax.imshow(plt.imread(REF / f"jung_fig5{panel}.png"))
        for case, color in zip(PUBLISHED, ["#00aedb", "#8e32b3"]):
            data = source(case, panel)
            shown = data["visible"] == 1
            x = data["page_x_pt"][shown]*scale-dx
            y = data["page_y_pt"][shown]*scale-dy
            ax.scatter(x, y, s=13, facecolor="none", edgecolor=color, lw=.8,
                       label=f"{NAMES[case]}   ·   {len(x)} vertices")
        ax.set_axis_off()
        ax.legend(loc="upper center", bbox_to_anchor=(.5, .005), ncol=2)
    fig.suptitle("Jung et al. (2025)    /    Fig. 5     •     Visible vector vertices on the original panels",
                 fontsize=14, weight="bold")
    fig.subplots_adjust(left=.01, right=.99, bottom=.08, top=.91, wspace=.03)
    fig.savefig(REF / "fig5_digitization_overlay.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def with_markers(ax, case, u, t, u_paper, t_paper, stride):
    ax.plot(u, t, color=COLORS[case], label=NAMES[case])
    ax.plot(u_paper[::stride], t_paper[::stride], linestyle="none", marker=MARKERS[case],
            ms=4.4, markerfacecolor="white", color=COLORS[case], markeredgewidth=1.15)


def comparison():
    fig, ((ka, ta), (zoom, err)) = plt.subplots(2, 2, figsize=(12, 8.1), layout="constrained")
    axes_style(ka, "A    Prescribed conductivity  ·  Fig. 5c", "Conductivity  [W/(m K)]")
    axes_style(ta, "B    Temperature  ·  1,000 elements", "Temperature  [K]")
    axes_style(zoom, "C    Zero-porosity path at the frame edge", "Conductivity  [W/(m K)]", (.95, 1))
    axes_style(err, "D    Temperature difference", "PALM − Fig. 5b  [K]")
    err.axhline(0, lw=.9, color="#758693")
    ka.axhline(50, color="#8395a3", ls=":", lw=1.2)
    for case in PUBLISHED:
        path = folder(case, 1000)
        curve = source(case, "c")
        u, k = curve["u"], curve["k_W_m_K"]
        shown = curve["visible"] == 1
        model = read(path / "final_profile.csv")
        paper = source(case, "b")
        data = read(path / "paper_comparison.csv")
        ka.plot(u[shown], k[shown], color=COLORS[case], label=NAMES[case])
        with_markers(ta, case, model["u"], model["T_K"], paper["u"], paper["T_K"], 3)
        err.plot(data["u"], data["PALM_minus_fig5b_K"], color=COLORS[case], lw=1.5)
        if case == "zero_porosity":
            clip = read(path / "visible_comparison.csv")["u"][-1]
            j = int(shown.sum())
            for ax in (ka, zoom):
                ax.plot([u[j-1], clip], [k[j-1], 50], color=COLORS[case])
                ax.plot(np.r_[clip, u[j:]], np.r_[50, k[j:]], color=AMBER, lw=1.5, ls="--")
            zoom.plot(u[shown], k[shown], ".-", color=COLORS[case], label="Visible vertices")
            zoom.scatter(u[j:], k[j:], color=AMBER, s=16, zorder=3, label="Clipped PDF vertices")
            zoom.plot(1, model["k_W_m_K"][-1], marker="D", mfc="white", mec=INK,
                      ms=5, clip_on=False, label="Model surface knot")
            zoom.axhline(50, color="#8395a3", ls=":", lw=1.2)
            zoom.text(.951, 50.17, "Fig. 5c ceiling", color="#525f68", fontsize=9)
            zoom.annotate(f"r/R = {clip:.4f}", xy=(clip, 50), xytext=(.984, 46.5),
                          arrowprops=dict(arrowstyle="->", color=INK), fontsize=9)
            zoom.set(ylim=(40, 52.6), xticks=np.linspace(.95, 1, 6))
    ka.set_ylim(10, 54)
    ka.legend(loc="upper left", ncol=2, fontsize=8.6)
    ta.legend(handles=[Line2D([], [], color=INK, label="PALM"),
                       Line2D([], [], marker="o", mfc="white", ls="", color=INK,
                              label="Fig. 5b vertices (subset)")], loc="lower left")
    zoom.legend(loc="lower right", fontsize=8.4)
    err.set_ylim(-.065, .065)
    fig.suptitle("DP-81    /    Radial heat balance at 3.6 at.% burnup", weight="bold", size=15)
    save(fig, "comparison")


def visible():
    fig, (ax, err) = plt.subplots(1, 2, figsize=(12, 4.4), layout="constrained")
    axes_style(ax, "A    Temperature drop to the last shared radius", r"$T(r)-T(r_b)$  [K]")
    axes_style(err, "B    Difference in temperature drop", "Integral − Fig. 5b  [K]")
    err.axhline(0, lw=.9, color="#758693")
    for case in PUBLISHED:
        d = read(folder(case, 1000) / "visible_comparison.csv")
        u = d["u"]
        with_markers(ax, case, u, d["integral_drop_K"], u, d["fig5b_drop_K"], 430)
        err.plot(u, d["difference_K"], lw=1.6, color=COLORS[case],
                 label=f"{NAMES[case]}    $r_b/R$ = {u[-1]:.6f}")
    ax.legend(handles=[Line2D([], [], color=INK, label="Integral of visible conductivity"),
                       Line2D([], [], marker="o", color=INK, ls="", mfc="white",
                              label="Fig. 5b (interpolated)")], loc="lower left")
    err.set_ylim(-.065, .119)
    err.legend(loc="upper left")
    fig.suptitle("DP-81    /    Visible paths only", weight="bold", size=15)
    save(fig, "visible_comparison")


def refinement():
    fig, (ax, bars) = plt.subplots(1, 2, figsize=(12, 4.3), layout="constrained")
    axes_style(ax, "A    Mesh refinement", "2,000 − 1,000 elements  [mK]")
    profile = read(OUT / "refinement_profile.csv")
    for case in CASES:
        ax.plot(profile["u"], 1000*profile[case+"_K"], lw=1.15,
                color=COLORS[case], label=NAMES[case])
    ax.legend(ncol=3, loc="upper left", fontsize=8.4)
    ax.set_ylim(-.42, .49)
    info = json.loads((OUT / "verification.json").read_text())
    for i, nx in enumerate(("1000", "2000")):
        errors = [info[name][nx]["heat"]["outward_minus_power_W_m"] for name in CASES]
        h = bars.bar(np.arange(3)+(i-.5)*.36, errors, width=.33, color=["#245672", "#7ab4b2"][i],
                     label=f"{int(nx):,} elements")
        bars.bar_label(h, fmt="%.2f", padding=3, fontsize=9)
    bars.set_title("B    Outward heat flow from the surface slope", loc="left")
    bars.set(ylabel="Outward heat flow − line power  [W/m]", ylim=(-14.5, 0),
             xticks=range(3), xticklabels=[NAMES[c] for c in CASES])
    bars.legend(ncol=2, loc="lower center")
    bars.grid(axis="y", color="#e4e9ed", lw=.7)
    fig.suptitle("DP-81    /    Numerical diagnostics", weight="bold", size=15)
    save(fig, "refinement_comparison")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-only", action="store_true", help="Only plot the source overlay")
    args = parser.parse_args()
    overlay()
    if not args.reference_only:
        comparison()
        visible()
        refinement()
