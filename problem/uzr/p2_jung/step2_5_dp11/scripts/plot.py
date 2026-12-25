"""Step 2.5 figures from stored reference and analysis tables only."""
import argparse
import json
import os
from pathlib import Path

os.environ["MPLCONFIGDIR"] = str(Path(__file__).resolve().parents[1]/".cache/matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from comparison import PROFILES, metadata, raster_segments, reference
from heat import OUT, REF, directory, read
from matplotlib.lines import Line2D

BLUE, RED, TEAL, INK, GOLD = "#134c77", "#c43829", "#008577", "#162837", "#ac6904"
XLABEL = r"Normalized radius  $r/R$"
LABELS = dict(c="Zr atom fraction",phi="Gamma phase fraction",eta_alpha="Alpha phase fraction",
              eta_beta="Beta phase fraction",T_K="Temperature  [K]",k_W_m_K="Conductivity  [W/(m K)]",
              P="Porosity",P_c="Sodium correction factor")
DASH = (0,(4,2.1))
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


def layout(title, handles, rows=2):
    fig, axes = plt.subplots(rows, 2, figsize=(12.6, 8.6 if rows == 2 else 5.0), squeeze=False)
    fig.subplots_adjust(top=.84 if rows == 2 else .73, bottom=.08 if rows == 2 else .14,
                        left=.071, right=.98, hspace=.37, wspace=.20)
    fig.suptitle(title, weight="bold", fontsize=15, y=.985)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .945 if rows == 2 else .91),
               ncol=len(handles), fontsize=10, handlelength=2.7, columnspacing=1.35)
    return fig, axes.ravel()


def style(label, color=INK, ls="-"):
    return Line2D([], [], color=color, label=label,ls=ls)


PIE = Line2D([], [], color="#8796a0", ls="", marker="s", ms=4, label="PIE")


def overlay():
    fig,ax = plt.subplots(figsize=(12.5,8.6))
    ax.imshow(plt.imread(REF/"jung_fig4.jpg"))
    for field in PROFILES:
        for seg in raster_segments(field):
            ax.scatter(seg["x_px"],seg["y_px"],s=6,facecolor="white",edgecolor="#008682",lw=.45)
    pie = reference("pie")
    for x,y in zip(pie["x_px"],pie["y_px"]):
        ax.add_patch(plt.Rectangle((x-7,y-7),14,14,fill=False,color="#ce63ba",lw=.7))
    ax.scatter(pie["x_px"],pie["y_px"],s=10,marker="+",lw=.8,c="#fbd2ed")
    ax.set(xlim=(0,954),ylim=(702,0))
    ax.set_axis_off()
    ax.set_title("Jung et al. (2025)   /   Fig. 4    •    Visible strokes and resolved PIE squares",
                 loc="left",pad=10)
    fig.savefig(REF/"fig4_digitization_overlay.png",dpi=180,bbox_inches="tight")
    plt.close(fig)


def measured(ax):
    d = reference("pie")
    ax.scatter(d["u"],d["c"],marker="s",color="#798896",alpha=.68,s=16,zorder=2)


def traces(ax,key):
    for seg in raster_segments(key):
        ax.plot(seg["u"],seg[key],color=RED,ls=DASH,lw=2,zorder=4)


def predicted(mesh):
    base = directory("baseline",mesh)
    f = read(base/"final_profile.csv")
    n = len(f)-1
    fig,axes = layout(f"DP-11   /   Composition and phases at 7.7 at.% burnup    •    {n:,} elements",
        [style("PALM",BLUE), style("Jung Fig. 4, visible strokes",RED,DASH),
         style("Printed zone boundaries","#657a8a",":"),PIE])
    for ax,key in zip(axes,PROFILES):
        axis(ax,LABELS[key])
        for x in metadata()["zone_u"]:
            ax.axvline(x,lw=1.2,color="#657a8a",ls=":")
        ax.plot(f["u"],f[key],color=BLUE)
        traces(ax,key)
    measured(axes[0])
    save(fig,base.relative_to(OUT)/"comparison")


def detail():
    fig,axes = layout("DP-11   /   Where does Zr fall below its initial fraction?",
                      [style("PALM",BLUE),style("Jung Fig. 4",RED,DASH),
                       style("Initial Zr",TEAL,":"),PIE],1)
    d = read(OUT/"final_profile.csv")
    for ax,lims,title in zip(axes,((.34,.82),(.85,1.)),("Interior trough","Surface decline")):
        axis(ax,LABELS["c"],title)
        ax.plot(d["u"],d["c"],color=BLUE)
        ax.axhline(.23,color=TEAL,ls=":",lw=1.25)
        measured(ax)
        traces(ax,"c")
        ax.set(xlim=lims,ylim=(-.01,.61 if lims[0]<.5 else .30))
    save(fig,"depletion")


def thermal():
    f = read(OUT/"final_profile.csv")
    dry = read(directory("dry")/"final_profile.csv")
    fig,axes = layout("DP-11   /   Calculated heat and porosity fields",
                      [style("Baseline, 5% Na",BLUE),style("Dry control",GOLD,DASH)])
    for ax,key in zip(axes,("T_K","k_W_m_K","P","P_c")):
        axis(ax,LABELS[key])
        ax.plot(f["u"],f[key],color=BLUE)
        ax.plot(dry["u"],dry[key],color=GOLD,ls=DASH,lw=1.7)
    save(fig,"thermal_profiles")


def diagnosis():
    source = json.loads((OUT/"verification.json").read_text())["source"]
    report = json.loads((OUT/"summary.json").read_text())
    data = read(OUT/"crossing_bound.csv")
    edge = source["markers"]["alpha_beta"][0]["bracket"]
    limit = source["bounds"][-1]["minimum_crossing_u"]
    eq = report["regions"]["alpha_beta_equality"][0]["u"]
    fig,axes=layout("DP-11   /   Can the steady heat balance place the phase crossing here?",
                    [style("Fig. 4 crossing",RED),style("Earliest allowed crossing",TEAL,":"),
                     style("PALM crossing",BLUE,DASH)],1)
    for ax,label,title in zip(axes,("Phase fraction","Conductivity  [W/(m K)]"),
        ("Published phase fractions","Harmonic mean required outside the crossing")):
        axis(ax,label,title)
        ax.set_xlim(.59,.87)
        ax.axvspan(*edge,color=RED,alpha=.22)
        ax.axvline(sum(edge)/2,color=RED,lw=1.4)
        ax.axvline(limit,color=TEAL,ls=":",lw=2)
        ax.axvline(eq,color=BLUE,ls=DASH,lw=1.6)
    for field,color in (("eta_alpha","#94388d"),("eta_beta","#a86204")):
        for seg in raster_segments(field):
            axes[0].plot(seg["u"],seg[field],color=color)
    axes[0].text(.61,.85,"Beta",color="#a86204",weight="bold")
    axes[0].text(.758,.64,"Alpha",color="#94388d",weight="bold")
    axes[1].plot(data["u"],data["required_k_W_m_K"],color=INK)
    axes[1].plot(data["u"],data["allowed_upper_W_m_K"],color=TEAL,lw=1.5)
    axes[1].set_ylim(14,50)
    axes[1].text(.603,30.2,"Upper bound",color=TEAL)
    axes[1].text(.608,46.7,"Required",color=INK)
    save(fig,"crossing_bound")


def controls():
    cases = (("baseline","Baseline",BLUE,"-"),("half_time","Half duration",GOLD,"-."),
             ("inventory","Initial Zr 0.225",TEAL,":"))
    fig,axes=layout("DP-11   /   Separate changes in duration and initial inventory",
                    [style(n,c,l) for _,n,c,l in cases]+[style("Jung Fig. 4",RED,DASH)])
    for ax,key in zip(axes,("c","phi","T_K","k_W_m_K")):
        axis(ax,LABELS[key])
        for case,_,color,ls in cases:
            f=read(directory(case)/"final_profile.csv")
            ax.plot(f["u"],f[key],color=color,ls=ls,lw=1.9)
        if key in PROFILES:
            traces(ax,key)
    save(fig,"sensitivity_comparison")


def history():
    cases=(("baseline","Baseline",BLUE,"-"),("half_time","Half duration",GOLD,"-."),
           ("dry","Dry control",TEAL,DASH))
    fig,axes=layout("DP-11   /   Evolution at the fuel center",
                    [style(n,c,l) for _,n,c,l in cases])
    for ax,label in zip(axes,(LABELS["c"],LABELS["T_K"],LABELS["k_W_m_K"],LABELS["P_c"])):
        axis(ax,label)
        ax.set(xlim=(0,7.7),xlabel="Burnup  [at.%]")
        ax.axvspan(1,1.5,alpha=.6,color="#d3e3ec",lw=0)
    for case,_,color,ls in cases:
        h=read(directory(case)/"thermal_history.csv")
        m=read(directory(case)/"sodium_history.csv")
        for ax,y in zip(axes,(h["center_c"],h["center_T_K"],m["center_k"],m["center_P_c"])):
            ax.plot(100*h["burnup"],y,color=color,ls=ls,lw=1.8)
    save(fig,"history")


def numerical():
    cases=(("mesh_500","500 elements",GOLD),("mesh_2000","2,000 elements",TEAL),
           ("time_half","50,000 s cap","#864398"),("time_quarter","25,000 s cap",RED),
           ("paired","Paired refinement",BLUE))
    fig,axes=layout("DP-11   /   Numerical changes relative to the main run",
                    [style(label,color) for _,label,color in cases])
    for ax,k in zip(axes,("c","T_K","k_W_m_K","phi")):
        axis(ax,"Difference in "+("Zr atom fraction" if k=="c" else LABELS[k][0].lower()+LABELS[k][1:]))
        for case,label,color in cases:
            d=read(OUT/"refinement_comparison.csv" if case=="paired" else
                   directory(case)/"baseline_comparison.csv")
            ax.plot(d["u"],d[k],color=color,lw=1.3)
    save(fig,"refinement_comparison")


def two_pins():
    d = read(OUT/"two_pin_profiles.csv")
    fig,axes = layout("Part 2   /   Fresh-start Baselines at each pin’s final burnup",
          [style("DP-81  •  3.6 at.%",BLUE), style("DP-11  •  7.7 at.%",GOLD,DASH)])
    for ax,key in zip(axes,("c","phi","T_K","k_W_m_K")):
        axis(ax,LABELS[key])
        for pin,color,ls in (("dp81",BLUE,"-"),("dp11",GOLD,DASH)):
            ax.plot(d["u"],d[f"{pin}_baseline_{key}"],color=color,ls=ls)
    save(fig,"two_pin_comparison")
    fig,axes = layout("PALM   /   Change of model and operating assumptions",
          [style("Part 1",TEAL,DASH), style("Part 2",BLUE)])
    for i,pin in enumerate(("dp81","dp11")):
        axis(axes[i],LABELS["c"],("DP-81","DP-11")[i])
        axis(axes[i+2],"Temperature above the surface  [K]")
        for case,color,ls in (("part1",TEAL,DASH),("baseline",BLUE,"-")):
            t=d[f"{pin}_{case}_T_K"]
            axes[i].plot(d["u"],d[f"{pin}_{case}_c"],color=color,ls=ls)
            axes[i+2].plot(d["u"],t-t[-1],color=color,ls=ls)
        axes[i].set_ylim(-.02,.69)
        axes[i+2].set_ylim(-3,98)
    save(fig,"part1_context")


def main(args):
    overlay()
    if args.reference_only:
        return
    predicted("main")
    detail()
    thermal()
    diagnosis()
    controls()
    history()
    two_pins()
    if not args.main_only:
        predicted("refinement")
        numerical()


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-only",action="store_true")
    parser.add_argument("--main-only",action="store_true")
    main(parser.parse_args())
