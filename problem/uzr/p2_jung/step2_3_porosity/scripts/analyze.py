"""Analyze saved Step 2.3 fields, the constant series and the dry feedback control."""
import argparse
import csv
import json

import numpy as np

from comparison import PANELS, compare, curve, inventory, metrics, reference, regions, sample
from diagnostics import completed, heat_balance, kks_checks, snapshot
from heat import (CASES, CONSTANTS, C0, DENSE_STEP, END_TIME, MESHES, OUT, POWER,
                  RADIUS, TS, directory, read, reduction, table, write_json)
from kinetics import FLUX_HEADER, flux_table
from thermodynamics import alpha_beta_switch

PROPERTIES = ("mean_porosity", "mean_reduction", "mean_k", "mean_k0")
FIELDS = (*PANELS, "P", "k0_W_m_K", "k_over_k0")


def fields(d):
    phi, t = d["phi"], d["T"]
    beta = (1-phi)*alpha_beta_switch(t)
    return dict(u=d["x"]/RADIUS, r_m=d["x"], r_um=d["x"]*1e6, c=d["c"], T_K=t,
                k_W_m_K=d["k"], k0_W_m_K=d["k0"], P=d["P"],
                k_over_k0=d["k"]/d["k0"], imposed_ratio=reduction(d["P"]),
                phi=phi, eta_alpha=1-phi-beta, eta_beta=beta,
                c_alpha_beta=d["c_alpha_beta"], c_gamma=d["c_gamma"], w=d["w"])


def compare_sources(case, out, final):
    u = final["u"]
    report = {}
    if case in CONSTANTS:
        for key, panel in PANELS.items():
            report[key] = compare(out/f"fig{panel}_comparison.csv", u, final[key], *curve(case, key))
    # A single digitization of the final PIE data, evaluated separately for each case.
    pie = reference("fig5a_pie")
    sample_c = sample(u, final["c"], pie["u"])
    d = sample_c-pie["c"]
    table(out/"pie_comparison.csv", u=pie["u"], r_m=pie["r_m"], PALM=sample_c,
          experimental=pie["c"], difference=d)
    report["PIE"] = dict(count=len(d), mean_signed=d.mean(), point_rmse=np.sqrt(np.mean(d*d)))
    return report


def analyze(case, mesh):
    out = directory(case, mesh)
    history, saved, solver = completed(case, mesh)
    checks, profiles, extrema, heat = {}, [], [], []
    ratio_error = 0.
    for i, row in enumerate(history):
        data = snapshot(case, mesh, i, row)
        k, k0, p = data["k"], data["k0"], data["P"]
        ca, cg = data["c_alpha_beta"], data["c_gamma"]
        ratio_error = max(ratio_error, max(abs(k/k0-reduction(p))))
        extrema.append([k.min(), k.max(), k0.min(), k0.max(), ca.min(), ca.max(),
                        cg.min(), cg.max(), p.min(), p.max(), p[0], p[-1], k[0], k0[0],
                        data["phi"][0]])
        heat.append(heat_balance(data, row["burnup"], case))
        if i not in saved:
            continue
        f = fields(data)
        profiles.append(dict(time_s=np.full_like(k, row["time"]),
                             burnup=np.full_like(k, row["burnup"]), **f))
        checks[str(int(saved[i]))] = dict(profile_index=i, burnup=row["burnup"],
            center_c=f["c"][0], center_T_K=f["T_K"][0], center_rise_K=f["T_K"][0]-TS,
            center_k_W_m_K=k[0], center_k0_W_m_K=k0[0], center_phi=f["phi"][0],
            center_P=p[0], surface_P=p[-1], mean_c=inventory(f["u"], f["c"]),
            **kks_checks(data), **heat[-1])
        if i == 0:
            initial = read(out/"initial_conditions.csv")
            for key in ("T", "c", "phi", "c_alpha_beta", "c_gamma", "w"):
                if not np.allclose(data[key], initial[key], atol=1e-12, rtol=1e-12):
                    raise ValueError(f"Initialization mismatch in {key}")
    final = fields(data)
    table(out/"final_profile.csv", **final)
    table(out/"burnup_profiles.csv", **{key: np.concatenate([p[key] for p in profiles])
                                      for key in profiles[0]})
    flux = flux_table(data)
    if not np.isfinite(flux).all():
        raise ValueError("Nonfinite flux")
    np.savetxt(out/"final_flux.csv", flux, delimiter=",", header=FLUX_HEADER, comments="")
    mean = history["mass"]/(np.pi*RADIUS**2)
    drift = mean-mean[0]
    times, b = history["time"], history["burnup"]
    ranges = {key: history[key] for key in ("c_min", "c_max", "T_min", "T_max", "phi_min", "phi_max")}
    extra = dict(zip(("k_min", "k_max", "k0_min", "k0_max", "ca_min", "ca_max", "cg_min", "cg_max",
                      "P_min", "P_max", "center_P", "surface_P", "center_k", "center_k0", "center_phi"),
                     np.array(extrema).T))
    ranges.update({k: v for k, v in extra.items() if k.endswith(("_max", "_min"))})
    props = {key: history[key] for key in PROPERTIES}
    table(out/"thermal_history.csv", time_s=times, dt_s=np.diff(times, prepend=0), burnup=b,
          center_c=history["center_c"], center_T_K=history["center_T"], mean_c=mean,
          drift=drift, **ranges)
    ramp = np.minimum(b/.01, 1.) if case == "phase" else np.ones_like(b)
    delta = {key: history[key]-np.array([item[key] for item in heat]) for key in PROPERTIES}
    table(out/"porosity_history.csv", time_s=times, burnup=b, factor=ramp,
          **extra, **props, **{key+"_minus_reconstructed": val for key, val in delta.items()})
    expected = POWER*(1-b)
    power, outward = history["linear_power"], history["outward_power"]
    table(out/"heat_balance.csv", time_s=times, burnup=b, expected_W_m=expected,
          source_W_m=power, source_minus_expected_W_m=power-expected, outward_W_m=outward,
          outward_minus_expected_W_m=outward-expected,
          **{key: [h[key] for h in heat] for key in heat[0] if key not in PROPERTIES})
    u = final["u"]
    report = dict(case=case, mesh=mesh, nx=MESHES[mesh][0], solver=solver, coupled=checks,
        initial_inventory=mean[0], final_inventory=mean[-1], max_abs_mean_drift=max(abs(drift)),
        max_relative_drift=max(abs(drift))/C0,
        all_step_extrema={key: (v.min() if key.endswith("min") else v.max()) for key, v in ranges.items()},
        max_source_error_W_m=max(abs(power-expected)), final_outward_W_m=outward[-1],
        max_abs_reaction_error_W_m=max(abs(h["reaction_minus_power_W_m"]) for h in heat),
        max_nodal_ratio_roundoff=ratio_error,
        max_abs_property_difference={k: max(abs(v)) for k, v in delta.items()},
        peak_center_K=max(history["center_T"]), peak_center_burnup=b[history["center_T"].argmax()],
        regions=regions(u, final["c"], u, final["T_K"], u, final["phi"]),
        comparisons=compare_sources(case, out, final))
    if case == "dense":
        # Compare both local dense runs with the corresponding saved Step 2.2 controls.
        prior = DENSE_STEP/"results"
        if mesh != "main":
            prior = prior/mesh
        old = read(prior/"final_profile.csv")
        if len(old) != len(u) or not np.allclose(old["u"], u, rtol=0, atol=1e-14):
            raise ValueError("Unexpected Step 2.2 mesh")
        report["step2_2_max_abs"] = {k:max(abs(final[k]-old[k])) for k in PANELS}
    write_json(out/"summary.json", report)
    print(case, mesh, solver["accepted_steps"], "steps,", solver["cutbacks"], "cutbacks, final",
          [float(final[key][0]) for key in PANELS], flush=True)
    return final, report


def response(mesh, runs):
    """Evaluate changes at the same radius, and compare case-level markers."""
    base = OUT if mesh == "main" else OUT/mesh
    ctrl, ref = runs["dense"]
    end = str(int(END_TIME))
    rows = []
    for case in (*CONSTANTS, "phase"):
        f, info = runs[case]
        state = info["coupled"][end]
        geo = info["regions"]
        lo = geo["interior_minimum"]
        ab = geo["alpha_beta_equality"]
        dense_lo = ref["regions"]["interior_minimum"]
        diff = {k:f[k]-ctrl[k] for k in FIELDS}
        table(directory(case, mesh)/"dense_comparison.csv", u=f["u"], r_m=f["r_m"], **diff)
        rows.append(dict(case=case, center_P=f["P"][0], center_c=f["c"][0],
            delta_c=diff["c"][0], center_T_K=f["T_K"][0], rise_K=state["center_rise_K"],
            delta_rise_K=diff["T_K"][0], center_k=f["k_W_m_K"][0],
            center_phi=f["phi"][0], gamma_edge_u=geo["central_gamma_u"],
            alpha_beta_u=ab[0]["u"] if ab else None,
            min_c=lo["c"] if lo else None, min_u_left=lo["u_span"][0] if lo else None,
            min_u_right=lo["u_span"][1] if lo else None,
            delta_min_c=lo["c"]-dense_lo["c"] if lo and dense_lo else None,
            depleted_width_u=geo["depleted_width_u"],
            delta_width_u=geo["depleted_width_u"]-ref["regions"]["depleted_width_u"],
            surface_c=f["c"][-1], max_drift=info["max_abs_mean_drift"],
            accepted=info["solver"]["accepted_steps"], cutbacks=info["solver"]["cutbacks"]))
    with (base/"response.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def refinement(case, main, fine):
    a, b = main[0], fine[0]
    u = b["u"]
    changes = {key:b[key]-sample(a["u"], a[key], u) for key in FIELDS}
    out = directory(case)
    table(out/"refinement_comparison.csv", u=u, r_m=b["r_m"], **changes)
    data = {k:dict(center=d[0], **metrics(u, d)) for k, d in changes.items()}
    for key in ("central_gamma_u", "depleted_width_u"):
        x, y = [info["regions"][key] for info in (main[1], fine[1])]
        data[key] = dict(main=x, refinement=y, difference=y-x if None not in (x, y) else None)
    write_json(out/"refinement_comparison.json", data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", choices=(*MESHES, "both"), default="both")
    selection = parser.parse_args().mesh
    runs = {}
    for m in MESHES if selection == "both" else (selection,):
        runs[m] = {c:analyze(c, m) for c in CASES}
        response(m, runs[m])
    if selection == "both":
        for c in CASES:
            refinement(c, runs["main"][c], runs["refinement"][c])
