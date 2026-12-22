"""Plot the gamma couple and Boltzmann–Matano diffusivities from saved tables."""

import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from analyze import load_csv


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    profile = load_csv(ROOT / "results/final_profile.csv")
    matano = load_csv(ROOT / "results/matano_comparison.csv")
    summary = json.loads((ROOT / "results/summary.json").read_text())
    hours = float(summary["time_s"]) / 3600
    measurements = load_csv(ROOT / "reference/muller_fig5b.csv")
    curve = load_csv(ROOT / "reference/li_fig5b_curve.csv")
    fig, ax = plt.subplots(figsize=(7.2, 4.5), constrained_layout=True)
    ax.plot(measurements["x_um"], measurements["x_U"], "o", mfc="none", ms=5,
            color="#b13a34", label="Muller measurements at 120 h (Li Fig. 5b)")
    ax.plot(curve["x_um"], curve["x_U"], color="0.35", lw=1.4,
            label="Li calculation at 120 h (Chevalier energy)")
    ax.plot(profile["x_um"], profile["x_U"], color="#2166ac", lw=2,
            label=f"PALM at {hours:.4g} h (Quaini energy + Li mobility)")
    ax.axvline(0, color="0.7", ls=":", lw=1)
    title = f"Single-phase γ diffusion couple · 1223 K · PALM {hours:.4g} h"
    if not summary["paper_time_passed"]:
        title += "\nExploratory comparison with the 120-h paper reference"
    ax.set(xlabel="Position (µm; paper zero / PALM initial contact)",
           ylabel="U atom fraction", xlim=(-800, 800), ylim=(0, 0.9),
           title=title)
    ax.grid(alpha=0.15)
    ax.legend(fontsize=8, loc="upper left")
    fig.savefig(ROOT / "results/profile_comparison.png", dpi=180)
    fig.savefig(ROOT / "results/profile_comparison.pdf")
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.4, 4), constrained_layout=True)
    ax.plot(matano["c_gamma"], matano["D_input_m2_s"], color="#2166ac", lw=2,
            label="Input mobility × free-energy curvature")
    ax.plot(matano["c_gamma"], matano["D_matano_m2_s"], "--", color="#cc6600", lw=1.8,
            label="Recovered from PALM profile")
    ax.set(xlabel="Zr atom fraction in γ", ylabel="Interdiffusivity (m²/s)",
           title="Boltzmann–Matano consistency check", yscale="log")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.15)
    fig.savefig(ROOT / "results/matano_comparison.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
