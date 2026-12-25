"""Step 2.4 figures from stored reference and analysis tables only."""
import argparse
import json
import os
from pathlib import Path

os.environ["MPLCONFIGDIR"] = str(Path(__file__).resolve().parents[1]/".cache/matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from comparison import PANELS, curve, raster_segments, reference
from heat import CONSTANTS, MESHES, OUT, PRINCIPAL, REF, SODIUM, directory, dry_directory, read
from matplotlib.lines import Line2D

BLUE, RED, TEAL, INK, GOLD = "#134c77", "#c43829", "#008577", "#162837", "#ac6904"
XLABEL = r"Normalized radius  $r/R$"
LABELS = ["Zr atom fraction", "Temperature  [K]", "Conductivity  [W/(m K)]", "Gamma phase fraction"]
plt.rcParams.update({"font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
    "axes.labelpad": 5, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#8094a2",
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 2, "pdf.fonttype": 42})


def save(fig, name):
    if not fig.axes or any(not any(len(line.get_xdata()) > 3 for line in ax.lines)
                           for ax in fig.axes):
        raise ValueError(f"Missing profile in {name}")
    for suffix in ("png", "pdf"):
        fig.savefig(OUT/f"{name}.{suffix}", dpi=180, bbox_inches="tight")
    print(name, flush=True)
    plt.close(fig)


def axis(ax, ylabel, title=None):
    if title:
        ax.set_title(title, loc="left", pad=9)
    ax.set(xlim=(0, 1), xlabel=XLABEL, ylabel=ylabel)
    ax.grid(color="#e3e9ef", lw=.7)


COLORS = {"dense":"#bb3036", "p10":"#225da1", "p20":"#00805d", "p30":"#d27600",
          "phase":"#734ca0"}
NAMES = dict(zip(COLORS, ["0%", "10%", "20%", "30%", "Phase-dependent"]))
COLORS.update(baseline=INK,na25="#2067bd",na50="#008367",phase="#9c7079",
              inventory="#ac5b0c",half_time="#02798d")
NAMES.update(baseline="5% Baseline",na25="25% Na",na50="50% Na",phase="Dry control",
             inventory="Initial Zr 0.225",half_time="142 days")
DASH = (0, (3.5, 2.4))


def overlay(number):
    info = json.loads((REF/f"fig{number}_digitization.json").read_text())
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
    fig.suptitle(f"Jung et al. (2025)    /    Fig. {number}    •    Vector calibration",
                 size=14, weight="bold")
    fig.subplots_adjust(top=.94, bottom=.01, left=.01, right=.99, wspace=.02, hspace=.03)
    fig.savefig(REF/f"fig{number}_digitization_overlay.png", dpi=185, bbox_inches="tight")
    plt.close(fig)


def layout(title, handles, rows=2):
    fig, axes = plt.subplots(rows, 2, figsize=(12.6, 8.6 if rows == 2 else 5.0), squeeze=False)
    fig.subplots_adjust(top=.84 if rows == 2 else .73, bottom=.08 if rows == 2 else .14,
                        left=.071, right=.98, hspace=.37, wspace=.20)
    fig.suptitle(title, weight="bold", fontsize=15, y=.985)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .945 if rows == 2 else .91),
               ncol=len(handles), fontsize=10, handlelength=2.7, columnspacing=1.35)
    return fig, axes.ravel()


def swatches(cases):
    return [Line2D([], [], color=COLORS[c], lw=2.5, label=NAMES[c]) for c in cases]


def image_overlay():
    fig, ax = plt.subplots(figsize=(11,8))
    ax.imshow(plt.imread(REF/"jung_fig3b.jpg"))
    for field in ("c","eta_alpha","eta_beta","phi"):
        for r in raster_segments(field):
            ax.scatter(r["x_px"],r["y_px"], s=6, facecolor="white",edgecolor=TEAL,lw=.35)
    ax.set(xlim=(945,1784),ylim=(605,0))
    ax.set_title("Fig. 3b    /    Retained stroke centers in the original JPEG", loc="left")
    ax.set_axis_off()
    fig.savefig(REF/"fig3b_digitization_overlay.png",dpi=180,bbox_inches="tight")
    plt.close(fig)


def style(label, color=INK, ls="-"):
    return Line2D([], [], color=color, label=label,ls=ls)


PIE = Line2D([], [], color="#8796a0", ls="", marker="s", ms=4, label="PIE")


def points(ax):
    data = reference("fig5a_pie")
    ax.scatter(data["u"], data["c"], marker="s", color="#8496a4",s=11, alpha=.58,zorder=1)


def published(mesh, number, single=None):
    cases = SODIUM if number == 6 else ("baseline","dense",*CONSTANTS)
    if single:
        cases = (single,)
    series = swatches(cases) if not single else []
    if number==6 and not single:
        series += [style("Dry control", COLORS["phase"], ":")]
    series += [style("PALM", BLUE if single else INK),
               style(f"Jung, Fig. {number}", RED if single else INK,DASH),PIE]
    if single and single in CONSTANTS:
        series.insert(0, style("PALM dry", GOLD, ":"))
        series[1].set_label("PALM with 5% Na")
    title = ("Sodium infiltration" if number == 6 else "Constant porosity with 5% Na and a dry dense control")
    if single:
        title = NAMES[single]+(" porosity" if single in CONSTANTS else " infiltration")
    fig,axes = layout(f"DP-81    /    {title}    •    {MESHES[mesh][0]:,} elements",series)
    points(axes[0])
    for ax, (key,panel),label in zip(axes,PANELS.items(),LABELS):
        axis(ax,label, f"Fig. {number}{panel[-1]}")
        if number==6 and not single:
            dry = read(dry_directory("phase",mesh)/"final_profile.csv")
            ax.plot(dry["u"],dry[key],":",color=COLORS["phase"],lw=1.65)
        if single and single in CONSTANTS:
            dry = read(dry_directory(single,mesh)/"final_profile.csv")
            ax.plot(dry["u"],dry[key],":",color=GOLD)
        for case in cases:
            root = dry_directory if case=="dense" else directory
            f = read(root(case,mesh)/"final_profile.csv")
            ax.plot(f["u"],f[key],color=BLUE if single else COLORS[case],lw=1.85)
        for case in cases:
            ax.plot(*curve(case,key,number),color=RED if single else COLORS[case],ls=DASH,lw=1.7)
        if key == "k_W_m_K" and number == 5 and not single:
            ax.set_ylim(top=51)
    name = "comparison" if number==6 or single else "fig5_comparison"
    base = directory(single or "baseline",mesh)
    if single == "baseline":
        name = "baseline_comparison"
    save(fig, base.relative_to(OUT)/name)


def source_identity():
    fig,axes = layout("DP-81    /    Do the published Baseline profiles coincide?",
        [style("Fig. 3b  •  visible strokes",TEAL),style("Fig. 5 black  /  Fig. 6 black",INK,DASH),
         style("Fig. 5 orange  •  30% porosity",GOLD,":")],1)
    for ax,field,label in zip(axes,("c","phi"),(LABELS[0],LABELS[3])):
        axis(ax,label)
        for r in raster_segments(field):
            ax.plot(r["u"],r[field],color=TEAL,lw=3.4)
        ax.plot(*curve("baseline",field),color=INK,ls=DASH,lw=1.75)
        ax.plot(*curve("p30",field),color="#ef9721",ls=":",lw=2.1)
    save(fig,"source_consistency")


def phases():
    info = json.loads((OUT/"verification.json").read_text())["fig3b"]
    fig,axes = layout("DP-81    /    Baseline composition and phases at 3.6 at.% burnup",
        [style("PALM, 5% Na",BLUE),style("Jung, Fig. 3b  •  visible strokes",RED,DASH),
         style("Printed zone lines","#64737d",":"),PIE])
    points(axes[0])
    f = read(OUT/"final_profile.csv")
    for ax,key,label in zip(axes,("c","phi","eta_alpha","eta_beta"),
                            (LABELS[0],LABELS[3],"Alpha phase fraction","Beta phase fraction")):
        axis(ax,label)
        for x in info["zone_u"]:
            ax.axvline(x,color="#64737d",lw=1.3,ls=":")
        ax.plot(f["u"],f[key],color=BLUE)
        for r in raster_segments(key):
            ax.plot(r["u"],r[key],ls=DASH,lw=1.9,color=RED)
    save(fig,"fig3b_comparison")


def fixed():
    fig,axes = layout("DP-81    /    Conductivity and heat balance at the published states",
        swatches(SODIUM)+[style("Printed law"),style("Plotted conductivity",INK,DASH)])
    for ax,label,title in zip(axes,(LABELS[2],"Difference  [W/(m K)]","Temperature difference  [K]",
                                    "Sodium level  [%]"),
                             ("Conductivity at published composition, T and phase",
                              "Printed law minus Fig. 6c",
                              "Integrated temperature minus Fig. 6b",
                              "Local level needed to recover Fig. 6c")):
        axis(ax,label,title)
    for case in SODIUM:
        d = read(directory(case)/"fixed_state_comparison.csv")
        x, color = d["u"], COLORS[case]
        axes[0].plot(x,d["k"],color=color)
        axes[0].plot(x,d["source_W_m_K"],color=color,ls=DASH)
        axes[1].plot(x,d["difference_W_m_K"],color=color)
        axes[2].plot(x,d["fixed_state_T_K"]-d["T_K"],color=color)
        axes[2].plot(x,d["prescribed_k_T_K"]-d["T_K"],color=color,ls=DASH,lw=1.4)
        axes[3].plot(x,d["inferred_p"]*100,color=color)
        axes[3].axhline(d["P_Na"][0]*100,color=color,ls=":",lw=1.25)
    axes[3].text(.04,.03,"Dotted lines show specified targets",transform=axes[3].transAxes,
                 fontsize=9,va="bottom",bbox=dict(facecolor="white",alpha=.9,edgecolor="none"))
    axes[3].set_ylim(-7,86)
    axes[1].axhline(0,color="#73828b",lw=1)
    save(fig,"fixed_state_comparison")


def history():
    cases = ("phase",*SODIUM)
    fig,axes = layout("DP-81    /    Porosity and sodium during irradiation",
                      [style("Dry control",COLORS["phase"],":")]+swatches(SODIUM))
    for ax,label in zip(axes,("Area mean porosity  [%]","Sodium level  [%]",
                              "Center temperature  [K]","Center Zr atom fraction")):
        axis(ax,label)
        ax.set(xlabel="Burnup  [at.%]",xlim=(0,3.6))
        ax.axvspan(1,1.5,color="#c4d9e7",alpha=.45,lw=0)
    for case in cases:
        root = dry_directory() if case=="phase" else directory(case)
        d = read(root/("porosity_history.csv" if case=="phase" else "sodium_history.csv"))
        f = read(root/"thermal_history.csv")
        for ax,y in zip(axes,(100*d["mean_porosity"],0*d["burnup"] if case=="phase"
                                  else 100*d["mean_P_Na"],f["center_T_K"],f["center_c"])):
            ax.plot(100*d["burnup"],y,color=COLORS[case],ls=":" if case=="phase" else "-",lw=1.8)
    axes[1].text(.04,.85,"Sodium ramp",transform=axes[1].transAxes,fontsize=9)
    save(fig,"sodium_history")


def effects():
    fig,axes = layout("DP-81    /    Change from the dry phase-dependent run",swatches(SODIUM))
    for ax,key,title in zip(axes,("direct_k","state_k","phase_k","k_W_m_K"),
        ("1    Sodium at fixed dry fields","2    Update composition and temperature",
         "3    Update phase-dependent porosity","Total conductivity change")):
        axis(ax,"Change  [W/(m K)]",title)
        ax.axhline(0,color="#73828b",lw=.85)
        for case in SODIUM:
            d = read(directory(case)/"dry_comparison.csv")
            ax.plot(d["u"],d[key],color=COLORS[case],lw=1.7)
    save(fig,"feedback")


def sensitivities():
    cases = ("baseline","inventory","half_time")
    fig,axes = layout("DP-81    /    Separate changes to initial composition and duration",
                      swatches(cases)+[style("Jung, Fig. 6",RED,DASH)])
    for ax,key,label in zip(axes,PANELS,LABELS):
        axis(ax,label)
        for case in cases:
            d = read(directory(case)/"final_profile.csv")
            ax.plot(d["u"],d[key],color=COLORS[case],lw=1.8)
        ax.plot(*curve("baseline",key),color=RED,ls=DASH,lw=1.65)
    save(fig,"sensitivity_comparison")


def surface():
    fig,axes = layout("DP-81    /    Interior depletion and the surface decline",
        swatches(SODIUM)+[style("PALM"),style("Jung, Fig. 6",INK,DASH),PIE],1)
    for i,ax in enumerate(axes):
        axis(ax,LABELS[0],["Interior","Outer 10% of the radius"][i])
        points(ax)
        for case in SODIUM:
            d = read(directory(case)/"final_profile.csv")
            ax.plot(d["u"],d["c"],color=COLORS[case])
            ax.plot(*curve(case,"c"),color=COLORS[case],ls=DASH)
        ax.set_xlim(*[(.22,.78),(.9,1)][i])
        ax.set_ylim(-.01,[.55,.34][i])
    save(fig,"depletion")


def numerical():
    palette = dict(COLORS,p10="#8c478f",p20="#c64034")
    fig,axes = layout("DP-81    /    Refined calculation minus main calculation",
                      [style(NAMES[c]+(" pores" if c in CONSTANTS else ""),palette[c])
                       for c in PRINCIPAL])
    for ax,key,label in zip(axes,PANELS,LABELS):
        axis(ax,"Change in "+label[0].lower()+label[1:] if key!="c" else "Change in Zr atom fraction")
        for case in PRINCIPAL:
            d = read(directory(case)/"refinement_comparison.csv")
            ax.plot(d["u"],d[key],color=palette[case],lw=1.3)
    save(fig,"refinement_comparison")


def main(args):
    REF.mkdir(exist_ok=True)
    for number in (5,6):
        overlay(number)
    image_overlay()
    if args.reference_only:
        return
    OUT.mkdir(exist_ok=True)
    source_identity()
    phases()
    fixed()
    history()
    effects()
    sensitivities()
    surface()
    for mesh in (("main",) if args.main_only else MESHES):
        for number in (5,6):
            published(mesh,number)
        for case in PRINCIPAL:
            published(mesh,6 if case in SODIUM else 5,case)
    if not args.main_only:
        numerical()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-only",action="store_true")
    parser.add_argument("--main-only",action="store_true")
    main(parser.parse_args())
