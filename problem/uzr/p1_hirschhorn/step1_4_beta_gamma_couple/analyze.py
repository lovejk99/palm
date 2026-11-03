"""Validate Step 1.4 using Hirschhorn 2020 Table 1 and Fig. 7.

Boltzmann-Matano analysis follows Eqs. 17-21. Interfacial concentrations are
excluded using phi=0.01 and 0.99, with interpolated endpoints in the integrals.
"""

import csv
import hashlib
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from thermodynamics import TEMPERATURE, VM, energy, switch


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, comments="#", encoding="utf-8")


def write_rows(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def kks_checks(data):
    """Reassemble the FE constraints with the same two Gauss points as MOOSE.

    KKS kernels impose weighted residuals, not exact nonlinear identities at
    each mesh node. Also report the nodal discrepancy so this distinction is
    explicit. Potential residuals are normalized by RT/Vm; mass by nodal volume.
    """
    dx = np.diff(data["x"])
    residuals = np.zeros((3, len(data)))
    volume = np.r_[dx[0]/2, (dx[:-1]+dx[1:])/2, dx[-1]/2]
    potential_scale = 8.31446261815324*TEMPERATURE/VM
    for coordinate in (-1/np.sqrt(3), 1/np.sqrt(3)):
        left, right = (1-coordinate)/2, (1+coordinate)/2
        values = {key: left*data[key][:-1]+right*data[key][1:]
                  for key in ("c", "phi", "c_beta", "c_gamma", "w")}
        h = switch(values["phi"])
        beta = energy("beta", values["c_beta"])[1]
        gamma = energy("gamma", values["c_gamma"])[1]
        errors = np.array([(1-h)*values["c_beta"]+h*values["c_gamma"]-values["c"],
                           (beta-gamma)/potential_scale, (beta-values["w"])/potential_scale])
        residuals[:, :-1] += errors*left*dx/2
        residuals[:, 1:] += errors*right*dx/2
    maxima = np.max(np.abs(residuals/volume), axis=1)
    h = switch(data["phi"])
    nodal_partition = np.max(np.abs((1-h)*data["c_beta"]+h*data["c_gamma"]-data["c"]))
    nodal_potential = np.max(np.abs(energy("beta", data["c_beta"])[1]
                                  -energy("gamma", data["c_gamma"])[1]))*VM
    return dict(weak_partition_residual=float(maxima[0]),
                weak_potential_equality_residual=float(maxima[1]),
                weak_potential_definition_residual=float(maxima[2]),
                normalized_residual_tolerance=1e-8, passed=bool(np.all(maxima < 1e-8)),
                nodal_partition_discrepancy=float(nodal_partition),
                nodal_potential_discrepancy_J_mol=float(nodal_potential))


def analyze_case(name):
    history = read(ROOT / "results" / f"{name}.csv")
    end_time = float(history["time"][-1])
    if not np.isclose(end_time, 59400, rtol=0, atol=1e-6):
        raise RuntimeError(f"{name}: expected a completed 16.5-hour run, found {end_time} s")
    final_step = len(history)-1
    candidates = list((ROOT / "results").glob(f"{name}_profile_*.csv"))
    # This MOOSE version executes FINAL after advancing the step counter once.
    paths = [path for path in candidates if int(path.stem.rsplit("_", 1)[1]) == final_step+1]
    if len(paths) != 1:
        raise RuntimeError(f"Cannot identify final profile for {name}: {paths}")
    data = read(paths[0])
    x, c, phi = data["x"], data["c"], data["phi"]
    if np.any(np.diff(x) <= 0) or np.min(np.diff(c)) < -1e-9:
        raise RuntimeError("Boltzmann-Matano analysis requires an ordered, monotone profile")
    plane = float(np.trapezoid(x, c)/(c[-1]-c[0]))
    area = np.r_[0.0, np.cumsum((x[:-1]+x[1:]-2*plane)/2*np.diff(c))]
    flux = area/(2*end_time)
    gradient = np.gradient(c, x, edge_order=2)
    diffusivity = np.divide(-flux, gradient, out=np.full_like(x, np.nan), where=gradient > 1e-6)
    diffusivity[(phi >= 0.01) & (phi <= 0.99)] = np.nan
    effective = {}
    edges = {}
    for phase, threshold in (("beta", 0.01), ("gamma", 0.99)):
        edge = float(np.interp(threshold, phi, x))
        concentration = float(np.interp(edge, x, c))
        edge_flux = float(np.interp(edge, x, flux))
        if phase == "beta":
            mask = x < edge
            xx, jj = np.r_[x[mask], edge], np.r_[flux[mask], edge_flux]
            denominator = c[0]-concentration
        else:
            mask = x > edge
            xx, jj = np.r_[edge, x[mask]], np.r_[edge_flux, flux[mask]]
            denominator = concentration-c[-1]
        effective[phase] = float(np.trapezoid(jj, xx)/denominator)
        edges[phase] = dict(x_um=edge*1e6, c_Zr=concentration)
    mass_error = float(np.max(np.abs(history["mass"]/history["mass"][0]-1)))
    # Plan section 1.4 permits small phase-field overshoots if recorded. Use
    # 1e-6 for this dimensionless diagnostic, without clipping any solution.
    phi_tolerance = 1e-6
    bounds = bool(np.min(history["c_min"]) > 0 and np.max(history["c_max"]) < 1
                  and np.min(history["phi_min"]) >= -phi_tolerance
                  and np.max(history["phi_max"]) <= 1+phi_tolerance)
    report = dict(time_s=end_time, timesteps=final_step,
                  phase_plane_um=float(np.interp(0.5, phi, x)*1e6),
                  matano_plane_um=plane*1e6, peak_flux_1e6_um_s=float(np.max(np.abs(flux))*1e12),
                  D_beta_effective_1e15_m2_s=effective["beta"]*1e15,
                  D_gamma_effective_1e15_m2_s=effective["gamma"]*1e15,
                  interface_edges=edges, max_relative_mass_error=mass_error,
                  mass_passed=mass_error < 1e-6, bounds_passed=bounds,
                  c_min=float(np.min(history["c_min"])), c_max=float(np.max(history["c_max"])),
                  phi_min=float(np.min(history["phi_min"])), phi_max=float(np.max(history["phi_max"])),
                  phi_overshoot_allowance=phi_tolerance,
                  kks=kks_checks(data))
    np.savetxt(ROOT / "results" / f"{name}_analysis.csv",
               np.column_stack((x*1e6, c, phi, data["c_beta"], data["c_gamma"],
                                data["w"], flux, diffusivity)), delimiter=",",
               header="x_um,c_Zr,phi,c_beta,c_gamma,w_J_m3,J_over_rho_m_s,D_matano_m2_s", comments="")
    return report, data, flux, diffusivity


def main():
    baseline, data, flux, diffusivity = analyze_case("beta_gamma")
    dictra, li_data, _, _ = analyze_case("dictra_gamma")
    values = dict(phase_plane=baseline["phase_plane_um"], peak_flux=baseline["peak_flux_1e6_um_s"],
                  D_beta_effective=baseline["D_beta_effective_1e15_m2_s"],
                  D_gamma_effective=baseline["D_gamma_effective_1e15_m2_s"])
    comparisons = []
    with (ROOT / "reference/table1.csv").open() as handle:
        for row in csv.DictReader(handle):
            value, target, tolerance = values[row["quantity"]], float(row["experiment"]), float(row["absolute_tolerance"])
            comparisons.append(dict(quantity=row["quantity"], unit=row["unit"], experiment=target,
                                    paper_simulation=float(row["paper_simulation"]), PALM=value,
                                    absolute_error=abs(value-target), tolerance=tolerance,
                                    passed=abs(value-target) <= tolerance))
    write_rows(ROOT / "results/paper_comparison.csv", comparisons)
    li_comparisons = []
    for row in read(ROOT / "reference/fig7_dictra_targets.csv"):
        value = float(np.interp(row["c_Zr"], li_data["c"], li_data["x"])*1e6)
        error = abs(value-float(row["paper_x_um"]))
        li_comparisons.append(dict(c_Zr=float(row["c_Zr"]), paper_x_um=float(row["paper_x_um"]),
                                   PALM_x_um=value, error_um=error, tolerance_um=float(row["tolerance_um"]),
                                   passed=bool(error <= row["tolerance_um"])))
    write_rows(ROOT / "results/dictra_comparison.csv", li_comparisons)
    thermo = json.loads((ROOT / "results/thermodynamic_check.json").read_text())
    passed = bool(all(row["passed"] for row in comparisons+li_comparisons)
                  and thermo["tie_line_passed"]
                  and all(case["mass_passed"] and case["bounds_passed"] and case["kks"]["passed"]
                          for case in (baseline, dictra)))
    inputs = [ROOT / name for name in ("step1_4.i", "thermodynamics.py", "analyze.py", "run.py",
                                       "digitize.py", "reference/table1.csv",
                                       "reference/fig7_dictra_targets.csv",
                                       "reference/fig7_current_work.csv", "reference/fig7_dictra_gamma.csv")]
    inputs.append(ROOT.parent / "step1_1_thermo/free_energies.py")
    inputs.append(ROOT.parents[3] / "doc/paper_Hirschhorn_2020")
    summary = dict(baseline=baseline, dictra_gamma=dictra, thermodynamics=thermo,
                   paper_comparisons=comparisons, dictra_comparisons=li_comparisons, all_passed=passed,
                   input_sha256={str(path.relative_to(ROOT.parents[3])):
                                 hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs})
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    # These curves are independent paper data, not values generated by the model.
    def curve(name):
        with (ROOT / "reference" / name).open() as handle:
            return np.genfromtxt((line for line in handle if not line.startswith("#")),
                                delimiter=",", names=True)
    reference = curve("fig7_current_work.csv")
    li_reference = curve("fig7_dictra_gamma.csv")
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    x = data["x"]*1e6
    axes[0].plot(reference["x_um"], reference["c_Zr"], color="0.65", lw=3, label="Paper simulation, Fig. 7")
    axes[0].plot(x, data["c"], color="#a93226", label="PALM")
    axes[0].set(xlabel="Position (µm)", ylabel="Zr atom fraction", xlim=(100, 500))
    axes[0].legend(fontsize=8)
    axes[1].plot(x, flux*1e12, color="#a93226")
    axes[1].axvline(baseline["phase_plane_um"], color="0.5", ls=":")
    axes[1].set(xlabel="Position (µm)", ylabel="BM flux (10⁻⁶ µm/s)", xlim=(100, 500))
    axes[2].plot(data["c"], diffusivity*1e15, color="#a93226")
    axes[2].set(xlabel="Zr atom fraction", ylabel="BM diffusivity (10⁻¹⁵ m²/s)",
                xlim=(0, 0.186), ylim=(0, 200))
    fig.suptitle("β/γ diffusion couple · 1023.15 K · 16.5 h")
    fig.tight_layout()
    for extension in ("png", "pdf"):
        fig.savefig(ROOT / "results" / f"baseline_comparison.{extension}", dpi=180)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(reference["x_um"], reference["c_Zr"], color="#d98880", lw=3, label="Paper fitted mobilities")
    ax.plot(x, data["c"], color="#922b21", ls="--", label="PALM fitted mobilities")
    ax.plot(li_reference["x_um"], li_reference["c_Zr"], color="#85c1e9", lw=3, label="Paper DICTRA γ")
    ax.plot(li_data["x"]*1e6, li_data["c"], color="#21618c", ls="--", label="PALM Li γ")
    ax.set(xlabel="Position (µm)", ylabel="Zr atom fraction", xlim=(100, 500), ylim=(-0.005, 0.20))
    ax.legend(fontsize=9)
    fig.tight_layout()
    for extension in ("png", "pdf"):
        fig.savefig(ROOT / "results" / f"dictra_comparison.{extension}", dpi=180)
    plt.close(fig)
    for row in comparisons:
        print(f"{row['quantity']}: paper {row['experiment']}, PALM {row['PALM']:.6g}, "
              f"tolerance {row['tolerance']}: {'PASS' if row['passed'] else 'FAIL'}")
    print("Fig. 7 Li-gamma check:", li_comparisons)
    print("All checks passed:", passed)
    return passed


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
