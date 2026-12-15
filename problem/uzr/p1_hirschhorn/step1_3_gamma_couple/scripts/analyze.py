"""Compare the final gamma couple with Li Fig. 5b and recover its diffusivity."""

import argparse
import csv
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]

import numpy as np

# Reuse the independently evaluated, checked materials; write nothing there.
sys.path[1:1] = [str(ROOT.parent / "step1_1_thermo/scripts"),
                str(ROOT.parent / "step1_2_gamma_kinetics/scripts")]
from free_energies import evaluate as free_energy
from gamma_mobilities import evaluate as mobility


def load_csv(path):
    with path.open() as handle:
        return np.genfromtxt((line for line in handle if not line.startswith("#")),
                             delimiter=",", names=True)


def save_csv(name, rows):
    with (ROOT / "results" / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def matano(x, uranium, time):
    """Constant-volume Boltzmann-Matano inversion of a monotone U profile.

    x_M = integral x du / (u_right-u_left)
    D(u) = -integral_{u_left}^u (x-x_M) du / (2*t*du/dx)
    Uses trapezoidal integration and centered spatial differences. End tails
    have ill-conditioned du/dx and are excluded from the reported check.
    """
    plane = np.trapezoid(x, uranium)/(uranium[-1]-uranium[0])
    area = np.r_[0.0, np.cumsum((x[1:]+x[:-1]-2*plane)/2*np.diff(uranium))]
    derivative = np.gradient(uranium, x, edge_order=2)
    diffusivity = np.divide(-area, 2*time*derivative,
                            out=np.full_like(x, np.nan), where=derivative > 0)
    return plane, diffusivity


PAPER_TIME_S = 432000.0
MATANO_RELATIVE_ERROR_LIMIT = 0.1


def compare_positions(targets, x_m, uranium):
    """Report errors on a common length scale without an unsupported pass/fail.

    targets contains the ordered 0.1, 0.5, 0.8 crossings. The experimental
    0.1-to-0.8 width is invariant under a common shift of the coordinate origin.
    """
    width = float(targets['paper_x_um'][-1]-targets['paper_x_um'][0])
    if width <= 0:
        raise ValueError('Reference crossing width must be positive')
    comparisons = []
    for target in targets:
        simulated = float(np.interp(target['x_U'], uranium, x_m)*1e6)
        signed_error = simulated-float(target['paper_x_um'])
        comparisons.append(dict(x_U=float(target['x_U']),
                                paper_x_um=float(target['paper_x_um']),
                                moose_x_um=simulated, signed_error_um=signed_error,
                                error_um=abs(signed_error),
                                error_percent_paper_width=100*abs(signed_error)/width))
    return comparisons


def main(exploratory=False):
    history = load_csv(ROOT / "results/gamma_couple.csv")
    time = float(history["time"][-1])
    hours = time/3600.0
    paper_time = np.isclose(time, PAPER_TIME_S, atol=1e-6, rtol=0)
    if not paper_time and not exploratory:
        raise RuntimeError(f"Paper validation requires 120 h (432000 s), found {hours:.4g} h. "
                           "Use --exploratory to analyze another duration against the 120-h reference.")
    # In this MOOSE version FINAL samples after incrementing the step counter;
    # the suffix equals the number of history rows, including the initial row.
    profile = ROOT / "results" / f"gamma_couple_profile_{len(history):04d}.csv"
    if not profile.exists():
        raise RuntimeError(f"Missing final profile matching this history: {profile.name}")
    data = load_csv(profile)
    x, c = data["x"], data["c_gamma"]
    if data.size != 1001 or not np.all(np.diff(x) > 0):
        raise RuntimeError("Expected 1001 ordered mesh nodes")
    uranium = 1-c
    if np.min(np.diff(uranium)) < -1e-10:
        raise RuntimeError("Nonmonotonic final profile; inversion needs review")
    mass_error = float(np.max(np.abs(history["mass"]/history["mass"][0]-1)))
    bounds_ok = bool(np.all((history["c_min"] > 0) & (history["c_max"] < 1)))
    key = load_csv(ROOT / "reference/key_positions.csv")
    comparisons = compare_positions(key, x, uranium)
    save_csv("paper_comparison.csv", comparisons)
    plane, recovered = matano(x, uranium, time)
    curvature = free_energy("original_gamma", c, 1223)[2]
    chemical = np.array([mobility(float(value), 1223)["M_c_gamma"] for value in c])
    supplied = chemical*curvature
    interior = (c >= 0.2) & (c <= 0.9)
    error = np.abs(recovered[interior]/supplied[interior]-1)
    bm_error = float(np.max(error))
    save_csv("matano_comparison.csv", [
        dict(c_gamma=float(ci), D_input_m2_s=float(di), D_matano_m2_s=float(dm),
             relative_error=float(e), passed=bool(e <= MATANO_RELATIVE_ERROR_LIMIT))
        for ci, di, dm, e in zip(c[interior], supplied[interior], recovered[interior], error)
    ])
    save_csv("final_profile.csv", [
        dict(x_um=float(xi*1e6), c_gamma=float(ci), x_U=float(ui), w_J_m3=float(wi))
        for xi, ci, ui, wi in zip(x, c, uranium, data["w"])
    ])
    paper_width = comparisons[2]["paper_x_um"]-comparisons[0]["paper_x_um"]
    computed_width = comparisons[2]["moose_x_um"]-comparisons[0]["moose_x_um"]
    summary = dict(
        time_s=time, paper_time_s=PAPER_TIME_S, paper_time_passed=bool(paper_time),
        exploratory=bool(exploratory),
        final_profile_file=profile.name, timesteps=len(history)-1,
        max_relative_mass_error=mass_error, mass_passed=mass_error < 1e-6,
        minimum_c=float(history["c_min"].min()), maximum_c=float(history["c_max"].max()),
        bounds_passed=bounds_ok, matano_plane_um=float(plane*1e6),
        matano_composition_range=[0.2, 0.9], matano_max_relative_error=bm_error,
        matano_passed=bm_error <= MATANO_RELATIVE_ERROR_LIMIT,
        paper_positions_total=len(comparisons),
        paper_position_max_error_um=max(row['error_um'] for row in comparisons),
        paper_position_errors_percent_width=[row['error_percent_paper_width'] for row in comparisons],
        width_paper_um=paper_width, width_moose_um=computed_width,
        width_ratio=computed_width/paper_width,
        width_relative_error=abs(computed_width/paper_width-1),
        approximate_diffusivity_ratio_from_width=(computed_width/paper_width)**2,
    )
    summary['numerical_checks_passed'] = bool(summary['mass_passed']
                                             and bounds_ok and summary['matano_passed'])
    refined_history_path = ROOT / "results/refined.csv"
    if refined_history_path.exists():
        refined_history = load_csv(refined_history_path)
        refined_profile = ROOT / "results" / f"refined_profile_{len(refined_history):04d}.csv"
        if not refined_profile.exists():
            raise RuntimeError(f"Missing final refined profile: {refined_profile.name}")
        refined = load_csv(refined_profile)
        refined_time = float(refined_history["time"][-1])
        if not np.isclose(refined_time, time, rtol=0, atol=1e-6):
            print("Skipping the mesh-refinement comparison: "
                  f"that run ended at {refined_time/3600:.4g} h.")
            refined = None
        if refined is not None:
            resolution = []
            for row in comparisons:
                refined_x = float(np.interp(row["x_U"], 1-refined["c_gamma"], refined["x"])*1e6)
                resolution.append(dict(x_U=row["x_U"], baseline_x_um=row["moose_x_um"],
                                       refined_x_um=refined_x,
                                       change_um=abs(refined_x-row["moose_x_um"])))
            save_csv("resolution_comparison.csv", resolution)
            summary["resolution_max_position_change_um"] = max(
                row["change_um"] for row in resolution)
            print("Refinement maximum position change: "
                  f"{summary['resolution_max_position_change_um']:.3f} um")
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=2)+"\n")

    for row in comparisons:
        print(f"x_U={row['x_U']}: paper {row['paper_x_um']:.2f}, "
              f"PALM {row['moose_x_um']:.2f} um; "
              f"absolute error {row['error_um']:.2f} um; "
              f"{row['error_percent_paper_width']:.2f}% of the experimental 0.1-to-0.8 width")
    print(f"Mass error: {mass_error:.3e}; bounds: {bounds_ok}")
    print(f"Matano plane: {plane*1e6:.3f} um; maximum D error: {bm_error:.2%} "
          f"(numerical check limit: {MATANO_RELATIVE_ERROR_LIMIT:.0%})")
    print(f"Profile width ratio: {computed_width/paper_width:.3f}")
    print(f"Numerical checks passed: {summary['numerical_checks_passed']}")
    if not summary['numerical_checks_passed']:
        print("Analysis tables were saved in results/. "
              "Run scripts/plot.py in the analysis environment to inspect the curves.")
    return summary['numerical_checks_passed']


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exploratory', action='store_true',
                        help='Allow other durations; label the paper reference as 120 h')
    args = parser.parse_args()
    raise SystemExit(0 if main(exploratory=args.exploratory) else 1)
