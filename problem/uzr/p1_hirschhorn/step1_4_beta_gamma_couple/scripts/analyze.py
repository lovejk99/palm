"""Report Step 1.4 results against Hirschhorn 2020 Table 1 and Fig. 7.

Boltzmann-Matano analysis follows Eqs. 17-21. Interfacial concentrations are
excluded using phi=0.01 and 0.99, with interpolated endpoints in the integrals.
"""

import csv
from functools import partial
import hashlib
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))
import numpy as np

from thermodynamics import energy, switch


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, comments="#", encoding="utf-8")


def write_rows(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def kks_checks(data, evaluate_energy, temperature, vm):
    """Reassemble the FE constraints with the same two Gauss points as MOOSE.

    KKS kernels impose weighted residuals, not exact nonlinear identities at
    each mesh node. Also report the nodal discrepancy so this distinction is
    explicit. Potential residuals are normalized by RT/Vm; mass by nodal volume.
    """
    dx = np.diff(data["x"])
    residuals = np.zeros((3, len(data)))
    volume = np.r_[dx[0]/2, (dx[:-1]+dx[1:])/2, dx[-1]/2]
    potential_scale = 8.31446261815324*temperature/vm
    for coordinate in (-1/np.sqrt(3), 1/np.sqrt(3)):
        left, right = (1-coordinate)/2, (1+coordinate)/2
        values = {key: left*data[key][:-1]+right*data[key][1:]
                  for key in ("c", "phi", "c_beta", "c_gamma", "w")}
        h = switch(values["phi"])
        beta = evaluate_energy("beta", values["c_beta"])[1]
        gamma = evaluate_energy("gamma", values["c_gamma"])[1]
        errors = np.array([(1-h)*values["c_beta"]+h*values["c_gamma"]-values["c"],
                           (beta-gamma)/potential_scale, (beta-values["w"])/potential_scale])
        residuals[:, :-1] += errors*left*dx/2
        residuals[:, 1:] += errors*right*dx/2
    maxima = np.max(np.abs(residuals/volume), axis=1)
    h = switch(data["phi"])
    nodal_partition = np.max(np.abs((1-h)*data["c_beta"]+h*data["c_gamma"]-data["c"]))
    nodal_potential = np.max(np.abs(evaluate_energy("beta", data["c_beta"])[1]
                                  -evaluate_energy("gamma", data["c_gamma"])[1]))*vm
    return dict(weak_partition_residual=float(maxima[0]),
                weak_potential_equality_residual=float(maxima[1]),
                weak_potential_definition_residual=float(maxima[2]),
                nodal_partition_discrepancy=float(nodal_partition),
                nodal_potential_discrepancy_J_mol=float(nodal_potential))


def analyze_case(name, thermo):
    temperature, vm, interaction = (float(thermo[key]) for key in
                                    ('T_K', 'Vm_m3_mol', 'beta_interaction_J_mol'))
    evaluate_energy = partial(energy, temperature=temperature, vm=vm, interaction=interaction)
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
    report = dict(time_s=end_time, timesteps=final_step, final_profile_file=paths[0].name,
                  phase_plane_um=float(np.interp(0.5, phi, x)*1e6),
                  matano_plane_um=plane*1e6, peak_flux_1e6_um_s=float(np.max(np.abs(flux))*1e12),
                  D_beta_effective_1e15_m2_s=effective["beta"]*1e15,
                  D_gamma_effective_1e15_m2_s=effective["gamma"]*1e15,
                  interface_edges=edges, max_relative_mass_error=mass_error,
                  c_min=float(np.min(history["c_min"])), c_max=float(np.max(history["c_max"])),
                  phi_min=float(np.min(history["phi_min"])), phi_max=float(np.max(history["phi_max"])),
                  kks=kks_checks(data, evaluate_energy, temperature, vm))
    np.savetxt(ROOT / "results" / f"{name}_analysis.csv",
               np.column_stack((x*1e6, c, phi, data["c_beta"], data["c_gamma"],
                                data["w"], flux, diffusivity)), delimiter=",",
               header="x_um,c_Zr,phi,c_beta,c_gamma,w_J_m3,J_over_rho_m_s,D_matano_m2_s", comments="")
    return report, data, flux, diffusivity


def main():
    thermo = json.loads((ROOT / "results/thermodynamic_check.json").read_text())
    baseline, _, _, _ = analyze_case("beta_gamma", thermo)
    dictra, li_data, _, _ = analyze_case("dictra_gamma", thermo)
    values = dict(phase_plane=baseline["phase_plane_um"], peak_flux=baseline["peak_flux_1e6_um_s"],
                  D_beta_effective=baseline["D_beta_effective_1e15_m2_s"],
                  D_gamma_effective=baseline["D_gamma_effective_1e15_m2_s"])
    comparisons = []
    with (ROOT / "reference/table1.csv").open() as handle:
        for row in csv.DictReader(handle):
            value, target = values[row["quantity"]], float(row["experiment"])
            comparisons.append(dict(quantity=row["quantity"], unit=row["unit"], experiment=target,
                                    paper_simulation=float(row["paper_simulation"]), PALM=value,
                                    signed_error=value-target, absolute_error=abs(value-target)))
    write_rows(ROOT / "results/paper_comparison.csv", comparisons)
    li_comparisons = []
    for row in read(ROOT / "reference/fig7_dictra_targets.csv"):
        value = float(np.interp(row["c_Zr"], li_data["c"], li_data["x"])*1e6)
        error = abs(value-float(row["paper_x_um"]))
        li_comparisons.append(dict(c_Zr=float(row["c_Zr"]), paper_x_um=float(row["paper_x_um"]),
                                   PALM_x_um=value, signed_error_um=value-float(row["paper_x_um"]), error_um=error))
    write_rows(ROOT / "results/dictra_comparison.csv", li_comparisons)
    inputs = [ROOT / name for name in ("step1_4.i", "scripts/thermodynamics.py", "scripts/analyze.py", "scripts/run.py",
                                       "scripts/digitize.py", "reference/table1.csv",
                                       "reference/fig7_dictra_targets.csv",
                                       "reference/fig7_current_work.csv", "reference/fig7_dictra_gamma.csv")]
    inputs.append(ROOT.parent / "step1_1_thermo/scripts/free_energies.py")
    inputs.append(ROOT.parents[3] / "doc/paper_Hirschhorn_2020")
    summary = dict(baseline=baseline, dictra_gamma=dictra, thermodynamics=thermo,
                   paper_comparisons=comparisons, dictra_comparisons=li_comparisons,
                   input_sha256={str(path.relative_to(ROOT.parents[3])):
                                 hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs})
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    for row in comparisons:
        print(f"{row['quantity']}: paper {row['experiment']}, PALM {row['PALM']:.6g}, "
              f"absolute difference {row['absolute_error']:.6g} {row['unit']}")
    print("Fig. 7 Li-gamma check:", li_comparisons)
    return summary


if __name__ == "__main__":
    main()
