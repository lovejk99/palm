"""Step 2.2 figures from stored reference and analysis tables only."""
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
from heat import OUT, REF, read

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


def overlay(fig_number):
    info = json.loads((REF/f"fig{fig_number}_digitization.json").read_text())
    n = 1 if fig_number == 3 else 2
    fig, axes = plt.subplots(n, n, figsize=(7, 6.7) if n == 1 else (12, 10), squeeze=False)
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
            if len(a) == 2:
                ax.plot(x, y, color="#008279", lw=1.1, ls="--")
            ax.scatter(x, y, marker="s" if pie else "o", s=14, facecolor="none",
                       edgecolor="#bc52c6" if pie else "#009fb5", lw=.8)
        ax.set_axis_off()
    fig.suptitle(f"Jung et al. (2025)    /    Fig. {fig_number}{'a' if n==1 else ''}"
                 + "    •    Visible curve vertices" + (" and PIE squares" if n == 2 else ""),
                 size=13, weight="bold")
    fig.subplots_adjust(top=.94, bottom=.01, left=.01, right=.99, wspace=.02, hspace=.03)
    suffix = "3a" if n == 1 else "5"
    fig.savefig(REF/f"fig{suffix}_digitization_overlay.png", dpi=185, bbox_inches="tight")
    plt.close(fig)


def initial():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    linear = read(OUT/"paper_initial.csv")
    solved = read(OUT/"initial_conditions.csv")
    axis(a, "Atom or phase fraction", "A    Prescribed fields and Fig. 3a")
    axis(b, "Temperature  [K]", "B    Initial heat equilibration")
    for field, label, color in zip(("c", "phi", "eta_alpha", "eta_beta"),
                                  ("Zr", "Gamma", "Alpha", "Beta"), (INK, GOLD, RED, BLUE)):
        ref = reference("fig3a_"+field)
        a.plot(linear["u"], linear[field], color=color, label=label)
        a.plot(ref["u"], ref[field], color=color, marker="o", ms=3.4, mfc="white",
               lw=.9, ls="--", markevery=max(1, len(ref)//20))
    a.set_ylim(-.025, .72)
    a.legend(ncol=4, loc="upper left")
    a.text(.02, .10, "Solid lines   prescribed fields\nDashed lines and circles   Fig. 3a", fontsize=9)
    b.plot(linear["u"], linear["T_K"], color=GOLD, ls="--", label="Paper’s linear starting guess")
    b.plot(linear["u"], solved["T"], color=BLUE, label="Heat equilibrium at zero burnup")
    b.legend(loc="upper right")
    fig.suptitle("DP-81    /    Initialization at a fixed Zr fraction of 0.23", weight="bold", size=14)
    save(fig, "initial_comparison")


def frozen():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.3), layout="constrained")
    axis(a, "Temperature  [K]", "A    Nonlinear heat solution")
    axis(b, "PALM − integral  [mK]", "B    Nodal differences")
    for name, color, label in [("fresh", BLUE, "0 at.%"), ("end", GOLD, "3.6 at.%")]:
        p = read(OUT/f"heat_checks/{name}_comparison.csv")
        a.plot(p["u"], p["PALM_K"], color=color, label=label)
        a.plot(p["u"][::65], p["integral_K"][::65], "o", color=color, mfc="white", ms=3.4)
        for n, root, ls in [(1000, OUT, "-"), (2000, OUT/"refinement", "--")]:
            d = read(root/f"heat_checks/{name}_comparison.csv")
            b.plot(d["u"], d["difference_K"]*1e3, ls=ls, color=color, label=f"{label}, {n} elements")
    a.legend(loc="lower left", title="Circles show the integral")
    b.legend(loc="upper right")
    fig.suptitle("DP-81    /    Uniform Zr fraction held at 0.23", weight="bold", size=14)
    save(fig, "heat_checks/comparison")


def fixed_state():
    d = read(OUT/"fixed_state_comparison.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    axis(a, LABELS[2], "A    Evaluate the formula at the published state")
    axis(b, "Formula − Fig. 5c  [W/(m K)]", "B    Conductivity difference")
    a.plot(d["u"], d["fig5c_W_m_K"], color=RED, ls="--", label="Jung Fig. 5c, zero porosity")
    for key, diff, color, label in [
            ("k0_W_m_K", "difference_W_m_K", BLUE, "Dense alloy"),
            ("trial_p05_W_m_K", "trial_minus_paper_W_m_K", TEAL, "5% sodium, diagnostic only")]:
        a.plot(d["u"], d[key], color=color, label=label)
        b.plot(d["u"], d[diff], color=color, label=label)
    for ax in a, b:
        ax.axvspan(d["u"][-1], 1, color="#e6ebef", lw=0)
    a.legend(loc="upper left")
    b.legend(loc="lower left")
    fig.suptitle("DP-81    /    Composition and temperature from Jung’s Figs. 5a and 5b",
                 weight="bold", size=14)
    save(fig, "fixed_state_comparison")


def comparison(out):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    d = read(out/"final_profile.csv")
    for ax, (key, panel), ylabel in zip(axes.flat, PANELS.items(), LABELS):
        axis(ax, ylabel, f"Fig. {panel}    {ylabel.split('  ')[0]}")
        p = read(out/f"fig{panel}_comparison.csv")
        ax.plot(d["u"], d[key], color=BLUE, label="PALM")
        ax.plot(p["u"], p["source"], ls="--", color=RED, label="Jung, zero porosity")
        if key == "c":
            pts = read(out/"pie_comparison.csv")
            ax.scatter(pts["u"], pts["experimental"], marker="s", color="#78848c", s=10,
                       alpha=.7, label="DP-81 PIE", zorder=1)
            ax.legend(loc="upper right")
        if panel == "5c":
            ax.axvspan(p["u"][-1], 1, color="#e6ebef")
            ax.text(.025, .88, "Gray band   Fig. 5c exceeds its axis limit",
                    transform=ax.transAxes, fontsize=9)
    fig.suptitle(f"DP-81    /    Dense alloy at 3.6 at.% burnup    •    {len(d)-1:,} elements",
                 weight="bold", size=15)
    save(fig, out/"comparison")


def surface():
    """Resolve the steep outer decrease separately from the interior minima."""
    coarse = read(OUT/"final_profile.csv")
    fine = read(OUT/"refinement/final_profile.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2), layout="constrained")
    for ax, field, label in zip(axes, ("c", "phi"), (LABELS[0], LABELS[3])):
        panel = PANELS[field]
        p = read(OUT/f"fig{panel}_comparison.csv")
        axis(ax, label, f"Fig. {panel}    {label}")
        ax.set_xlim(.95, 1.)
        ax.set_ylim(bottom=0, top=.28 if field == "c" else .48)
        ax.axvspan(p["u"][-1], 1, color="#e6ebef", lw=0)
        ax.plot(coarse["u"], coarse[field], color=BLUE, label="PALM, 1,000 elements")
        ax.plot(fine["u"][::4], fine[field][::4], ls="none", marker="o", ms=4,
                markerfacecolor="white", markeredgecolor=TEAL, label="PALM, 2,000 elements")
        ax.plot(p["u"], p["source"], ls="--", color=RED, label="Jung, zero porosity")
        peak = int(np.argmax(abs(p["difference"])))
        u = p["u"][peak]
        lo, hi = sorted((p["source"][peak], p["PALM"][peak]))
        ax.annotate("", xy=(u, lo), xytext=(u, hi),
                    arrowprops=dict(arrowstyle="<->", color=INK, lw=1.3))
        ax.text(u-.0015, (lo+hi)/2, f"Δ = {hi-lo:.4f}\n$r/R$ = {u:.3f}",
                ha="right", va="center", color=INK, fontsize=9)
    axes[0].legend(loc="lower left")
    axes[1].text(.03, .07, "Gray band   Beyond the final source vertex",
                 transform=axes[1].transAxes, fontsize=9)
    fig.suptitle("DP-81    /    Outer 5% of the radius at 3.6 at.% burnup", weight="bold", size=14)
    save(fig, "surface_comparison")


def study(evolution):
    name = "evolution_profiles" if evolution else "refinement_comparison"
    d = read(OUT/("burnup_profiles.csv" if evolution else name+".csv"))
    title = "Evolution with burnup" if evolution else "Paired refinement    •    2,000 minus 1,000 elements"
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.7), layout="constrained")
    for ax, key, ylabel in zip(axes.flat, PANELS, LABELS):
        axis(ax, ylabel if evolution else "Change in "+ylabel[0].lower()+ylabel[1:])
        if evolution:
            for b, color in zip(np.unique(d["burnup"]), ("#798a99", TEAL, GOLD, BLUE)):
                p = d[d["burnup"] == b]
                ax.plot(p["u"], p[key], color=color, label=f"{b*100:g} at.%")
        else:
            ax.plot(d["u"], d[key], color=BLUE, lw=1.3)
            ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3))
    if evolution:
        axes[0, 0].legend(loc="lower left", ncol=2)
    fig.suptitle("DP-81    /    "+title, weight="bold", size=14)
    save(fig, name)


def diagnosis():
    """All curves here end at the last common visible radius."""
    review = OUT/"review"
    k = read(review/"constitutive_comparison.csv")
    t = read(review/"temperature_comparison.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    axis(a, LABELS[2], "A    Conductivity at the temperature in Fig. 5b")
    axis(b, LABELS[1], "B    Reconstructing the center temperature")
    u = k["u"]
    a.set_ylim(25, 51)
    a.plot(u, k["fig5c_W_m_K"], color=RED, ls="--", label="Fig. 5c, zero porosity")
    a.plot(u, k["zero_Zr_W_m_K"], color=INK, lw=1.6, label="Dry upper bound, zero Zr")
    a.fill_between(u, k["zero_Zr_W_m_K"], k["fig5c_W_m_K"],
                   where=k["fig5c_W_m_K"] > k["zero_Zr_W_m_K"], color=RED, alpha=.15)
    a.plot(u, k["dense_W_m_K"], color=BLUE, label="Dry law at the Zr fraction in Fig. 5a")
    a.legend(loc="upper left")
    b.plot(t["u"], t["from_fig5a_k0_K"], color=BLUE, label="Fig. 5a composition with the dry law")
    b.plot(t["u"], t["from_fig5c_K"], color=TEAL, label="Prescribed Fig. 5c conductivity")
    b.plot(t["u"][::345], t["fig5b_K"][::345], marker="o", lw=0, ms=4.6,
           color=RED, markerfacecolor="white", label="Fig. 5b temperature")
    b.legend(loc="lower left")
    b.scatter(t["u"][-1], t["fig5b_K"][-1], s=21, color=INK, zorder=6)
    b.annotate(f"Shared boundary\n{t['fig5b_K'][-1]:.2f} K", (t["u"][-1], t["fig5b_K"][-1]),
               xytext=(.60, 905), fontsize=9, ha="left", arrowprops=dict(arrowstyle="->", color=INK))
    for ax in (a, b):
        ax.axvspan(u[-1], 1, color="#e6ebef", lw=0)
    fig.suptitle("DP-81    /    Checking the dry conductivity against Jung’s red curves",
                 size=14, weight="bold")
    save(fig, "review/diagnosis")


def sensitivities():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    series = [(OUT, "Main run", BLUE, "-"),
              (OUT/"review/inventory", "Initial Zr fraction 0.225", TEAL, "--"),
              (OUT/"review/half_time", "142 full-power days", GOLD, "-."),
              (OUT/"review/eq13", "Chemical divisor removed", "#735599", "-")]
    for ax, label, field in zip(axes, (LABELS[0], LABELS[3]), ("c", "phi")):
        panel = PANELS[field]
        axis(ax, label, f"Fig. {panel}    {label}")
        source = read(OUT/f"fig{panel}_comparison.csv")
        for folder, name, color, style in series:
            d = read(folder/"final_profile.csv")
            ax.plot(d["u"], d[field], color=color, ls=style, lw=1.7, label=name)
        ax.plot(source["u"], source["source"], color=RED, ls=":", lw=2.4, label="Jung, zero porosity")
    axes[0].legend(loc="lower left")
    fig.suptitle("DP-81    /    One change per coupled run at 3.6 at.% burnup", size=14, weight="bold")
    save(fig, "review/sensitivities")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reference-only", action="store_true")
    group.add_argument("--review-only", action="store_true")
    args = parser.parse_args()
    if not args.review_only:
        overlay(3)
        overlay(5)
    if not (args.review_only or args.reference_only):
        initial()
        frozen()
        fixed_state()
        comparison(OUT)
        comparison(OUT/"refinement")
        surface()
        study(True)
        study(False)
    if not args.reference_only:
        diagnosis()
        sensitivities()
