"""Analyze saved Step 2.4 profiles, paired dry controls and numerical sensitivities."""
import argparse
import csv
import json

import numpy as np

from comparison import PANELS, compare, compare_raster, curve, inventory, metrics, reference, regions, sample
from diagnostics import completed, heat_balance, kks_checks, snapshot
from heat import (B_END, CASES, CONSTANTS, DRY, EXTRAS, MESHES, OUT, POWER,
                  PRINCIPAL, RADIUS, ROOT, SODIUM, TS, controls, digest, directory,
                  dry_directory, initial_c, materials, read, reduction, table, target,
                  write_json)
from kinetics import FLUX_HEADER, flux_table
from thermodynamics import alpha_beta_switch

PROPERTIES = ("mean_porosity", "mean_reduction", "mean_k", "mean_k0",
              "mean_P_Na", "mean_P_c", "mean_k_Na")
FIELDS = (*PANELS, "P", "k0_W_m_K", "k_over_k0", "eta_alpha", "eta_beta")


def fields(d):
    phi, t = d["phi"], d["T"]
    beta = (1-phi)*alpha_beta_switch(t)
    return dict(u=d["x"]/RADIUS, r_m=d["x"], r_um=d["x"]*1e6, c=d["c"], T_K=t,
                k_W_m_K=d["k"], k0_W_m_K=d["k0"], P=d["P"],
                k_over_k0=d["k"]/d["k0"], imposed_ratio=reduction(d["P"])*d["P_c"],
                P_c=d["P_c"], P_Na=d["P_Na"], k_Na_W_m_K=d["k_Na"], k_dry_W_m_K=d["k_dry"],
                phi=phi, eta_alpha=1-phi-beta, eta_beta=beta,
                c_alpha_beta=d["c_alpha_beta"], c_gamma=d["c_gamma"], w=d["w"])


def compare_sources(case, out, final):
    u = final["u"]
    report = {}
    if case != "zero":
        fig = 5 if case in CONSTANTS else 6
        source = case if case in PRINCIPAL else "baseline"
        for key, panel in PANELS.items():
            report[key] = compare(out/f"fig{fig}{panel[-1]}_comparison.csv", u, final[key],
                                  *curve(source, key))
    if case == "baseline":
        report["fig3b"] = {key:compare_raster(out/f"fig3b_{key}_comparison.csv",
                                             key, u, final[key])
                            for key in ("c","phi","eta_alpha","eta_beta")}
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
        ratio_error = max(ratio_error, max(abs(k/k0-reduction(p)*data["P_c"])))
        pc = data["P_c"]
        # A bounded counterfactual at the same state quantifies any effect of
        # phase overshoot. The solver and stored fields always use raw phi.
        bounded = materials(case,data["c"],data["T"],np.clip(data["phi"],0.,1.),row["burnup"])
        extrema.append([k.min(), k.max(), k0.min(), k0.max(), ca.min(), ca.max(),
                        cg.min(), cg.max(), p.min(), p.max(), p[0], p[-1], k[0], k0[0],
                        data["phi"][0], pc[0], pc.min(), pc.max(),
                        max(abs(k-bounded["k"])),max(abs(p-bounded["P"]))])
        heat.append(heat_balance(data, row["burnup"], case))
        if i not in saved:
            continue
        f = fields(data)
        profiles.append(dict(time_s=np.full_like(k, row["time"]),
                             burnup=np.full_like(k, row["burnup"]), **f))
        checks[str(int(saved[i]))] = dict(profile_index=i, burnup=row["burnup"],
            center_c=f["c"][0], center_T_K=f["T_K"][0], center_rise_K=f["T_K"][0]-TS,
            center_k_W_m_K=k[0], center_k0_W_m_K=k0[0], center_phi=f["phi"][0],
            center_P=p[0], center_P_c=pc[0], surface_P=p[-1], mean_c=inventory(f["u"], f["c"]),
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
                      "P_min", "P_max", "center_P", "surface_P", "center_k", "center_k0", "center_phi",
                      "center_P_c", "Pc_min", "Pc_max", "phase_effect_k_max", "phase_effect_P_max"),
                     np.array(extrema).T))
    ranges.update({k: v for k, v in extra.items() if k.endswith(("_max", "_min"))})
    props = {key: history[key] for key in PROPERTIES}
    table(out/"thermal_history.csv", time_s=times, dt_s=np.diff(times, prepend=0), burnup=b,
          center_c=history["center_c"], center_T_K=history["center_T"], mean_c=mean,
          drift=drift, **ranges)
    ramp = np.minimum(b/.01, 1.) if CASES[case] is None else np.ones_like(b)
    delta = {key: history[key]-np.array([item[key] for item in heat]) for key in PROPERTIES}
    table(out/"sodium_history.csv", time_s=times, burnup=b, factor=ramp,
          **extra, **props, **{key+"_minus_reconstructed": val for key, val in delta.items()})
    expected = POWER*(1-b)
    power, outward = history["linear_power"], history["outward_power"]
    table(out/"heat_balance.csv", time_s=times, burnup=b, expected_W_m=expected,
          source_W_m=power, source_minus_expected_W_m=power-expected, outward_W_m=outward,
          outward_minus_expected_W_m=outward-expected,
          **{key: [h[key] for h in heat] for key in heat[0] if key not in PROPERTIES})
    u = final["u"]
    report = dict(case=case, mesh=mesh, nx=controls(case, mesh)[0], sodium=target(case), solver=solver, coupled=checks,
        initial_inventory=mean[0], final_inventory=mean[-1], max_abs_mean_drift=max(abs(drift)),
        max_relative_drift=max(abs(drift))/initial_c(case),
        all_step_extrema={key: (v.min() if key.endswith("min") else v.max()) for key, v in ranges.items()},
        max_source_error_W_m=max(abs(power-expected)), final_outward_W_m=outward[-1],
        max_abs_reaction_error_W_m=max(abs(h["reaction_minus_power_W_m"]) for h in heat),
        max_nodal_ratio_roundoff=ratio_error,
        max_abs_property_difference={k: max(abs(v)) for k, v in delta.items()},
        peak_center_K=max(history["center_T"]), peak_center_burnup=b[history["center_T"].argmax()],
        regions=regions(u, final["c"], u, final["T_K"], u, final["phi"],initial_c(case)),
        comparisons=compare_sources(case, out, final))
    write_json(out/"summary.json", report)
    print(case, mesh, solver["accepted_steps"], "steps,", solver["cutbacks"], "cutbacks, final",
          [float(final[key][0]) for key in PANELS], flush=True)
    return final, report


def load_json(path):
    return json.loads(path.read_text())


def dry(case, mesh):
    """Validate provenance for each reused Step 2.3 calculation."""
    root = dry_directory(case,mesh)
    rec = load_json(root/"execution.json")
    if not rec["completed"] or digest(root/"porous.csv") != rec["history_sha256"]:
        raise ValueError(f"Incomplete dry calculation {root}")
    for filename, sha in rec["input_sha256"].items():
        if digest(DRY/filename) != sha:
            raise ValueError(f"Stale dry run {filename}")
    for name in ("kinetics.i","parameters.i"):
        if digest(ROOT/"inputs"/name) != rec["input_sha256"]["inputs/"+name]:
            raise ValueError(f"Transport inputs differ in {name}")
    match = directory(case if case in CONSTANTS else "baseline", mesh)
    wet_rec = load_json(match/"execution.json")
    if wet_rec["application_sha256"] != rec["application_sha256"]:
        raise ValueError("Solver executable changed since dry control")
    cfg = load_json(match/"case.json")
    cfg.update(case=case, sodium=0.)
    if case == "dense":
        cfg.update(phase_porosity=False, fixed_porosity=0.)
    if cfg != load_json(root/"case.json"):
        raise ValueError(f"Dry controls differ for {case}")
    if digest(root/"initial_conditions.csv") != digest(match/"initial_conditions.csv"):
        raise ValueError(f"Different initial fields for {case}")
    f = read(root/"final_profile.csv")
    raw = root/rec["final_name"]
    if raw.exists():
        if digest(raw) != rec["final_sha256"]:
            raise ValueError(f"Dry final state changed in {root}")
        data = read(raw)
        for col in ("c","phi","T","c_gamma","c_alpha_beta","w","x"):
            if not np.array_equal(data[col], f[{"T":"T_K","x":"r_m"}.get(col,col)]):
                raise ValueError(f"Changed final {col} for {case}")
    info = load_json(root/"summary.json")
    if len(f) != cfg["nx"]+1 or info["solver"]["end_time_s"] != cfg["end_time_s"]:
        raise ValueError("Incomplete dry fields")
    return f,info


def dry_change(case, mesh, wet, ctrl):
    """Turn on sodium at the dry state, then allow the coupled fields to change."""
    out = directory(case,mesh)
    if not np.array_equal(wet["u"],ctrl["u"]):
        raise ValueError("Mismatched wet and dry meshes")
    imposed = materials(case, ctrl["c"],ctrl["T_K"],ctrl["phi"],B_END)
    if not np.allclose(imposed["k_dry"],ctrl["k_W_m_K"],rtol=2e-14,atol=1e-13):
        raise ValueError("Incompatible dry law")
    direct = imposed["k"]-ctrl["k_W_m_K"]
    feedback = wet["k_W_m_K"]-imposed["k"]
    intermediate = materials(case,wet["c"],wet["T_K"],ctrl["phi"],B_END)
    state_k = intermediate["k"]-imposed["k"]
    phase_k = wet["k_W_m_K"]-intermediate["k"]
    changes = {k:wet[k]-ctrl[k] for k in FIELDS}
    table(out/"dry_comparison.csv", u=wet["u"], r_m=wet["r_m"], direct_k=direct,
          feedback_k=feedback, state_k=state_k, phase_k=phase_k, **changes)
    history = read(out/"sodium.csv")
    previous = read(dry_directory(case if case in CONSTANTS else "phase",mesh)/"porous.csv")
    last = B_END if case == "zero" else .01
    a,b = [x[x["burnup"] <= last+1e-13] for x in (history, previous)]
    same = np.array_equal(a["time"],b["time"])
    shared = {k:max(abs(a[k]-b[k])) for k in b.dtype.names} if same else {}
    return dict(dry_state_sha256=digest(dry_directory(case if case in CONSTANTS
                else "phase",mesh)/"final_profile.csv"), through_B=last,
                identical_times=same, common_history_max_abs=shared,
                **{k:dict(center=d[0],**metrics(wet["u"],d))
                   for k,d in dict(changes,direct_k=direct,feedback_k=feedback,
                                   state_k=state_k,phase_k=phase_k).items()})


def write_rows(path, rows):
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def response(mesh, runs):
    base = directory("baseline",mesh)
    controls = {c:dry(c,mesh) for c in ("phase","dense",*CONSTANTS)}
    pairs = {c:dry_change(c,mesh,runs[c][0],controls[c if c in CONSTANTS else "phase"][0])
             for c in (*PRINCIPAL,"zero") if c in runs}
    write_json(base/"dry_comparison.json",pairs)
    baseline = runs["baseline"][0]
    rows = []
    for label, (f,info) in [*runs.items(), *(("dry_"+c,v) for c,v in controls.items())]:
        geo = info["regions"]
        ab, low = geo["alpha_beta_equality"], geo["interior_minimum"]
        rows.append(dict(case=label, center_P=f["P"][0], center_c=f["c"][0],
            delta_c=f["c"][0]-baseline["c"][0], center_T_K=f["T_K"][0], rise_K=f["T_K"][0]-TS,
            delta_rise_K=f["T_K"][0]-baseline["T_K"][0], center_k=f["k_W_m_K"][0],
            center_phi=f["phi"][0], gamma_edge_u=geo["central_gamma_u"],
            alpha_beta_u=ab[0]["u"] if ab else None,
            min_c=low["c"] if low else None, min_u_left=low["u_span"][0] if low else None,
            min_u_right=low["u_span"][1] if low else None, depleted_width_u=geo["depleted_width_u"],
            c_at_095=sample(f["u"],f["c"],.95), surface_c=f["c"][-1],
            max_drift=info["max_abs_mean_drift"], accepted=info["solver"]["accepted_steps"],
            cutbacks=info["solver"]["cutbacks"]))
    write_rows(base/"response.csv",rows)


def source_summary():
    rows = []
    for case in (*SODIUM,"dense",*CONSTANTS):
        c, t, k, phi = (curve(case,key) for key in PANELS)
        geo = regions(*c,*t,*phi)
        a, b = c[1][0], t[1][0]
        if case == "baseline":
            c_ref, t_ref = a, b
        rows.append(dict(case=case,center_c=a,change_c=a-c_ref,center_T_K=b,rise_K=b-TS,
            change_K=b-t_ref,center_k=k[1][0],center_phi=phi[1][0],
            gamma_edge_u=geo["central_gamma_u"],
            alpha_beta_u=next((p["u"] for p in geo["alpha_beta_equality"]),None),
            depleted_width_u=geo["depleted_width_u"], c_at_095=sample(*c,.95),
            last_c=c[1][-1],last_u=c[0][-1],covered_mean=geo["covered_mean"],
            full_mean_min=geo["inventory_contribution"],
            full_mean_max=geo["inventory_contribution"]+1-geo["area_coverage"]))
    write_rows(OUT/"source_response.csv",rows)


def difference(out, name, main, fine):
    a, b = main[0], fine[0]
    u = np.union1d(a["u"],b["u"])
    changes = {key:sample(b["u"], b[key], u)-sample(a["u"], a[key], u) for key in FIELDS}
    table(out/f"{name}.csv", u=u, r_m=RADIUS*u, **changes)
    data = {k:dict(center=d[0], **metrics(u, d)) for k, d in changes.items()}
    for key in ("central_gamma_u", "depleted_width_u"):
        x, y = [info["regions"][key] for info in (main[1], fine[1])]
        data[key] = dict(reference=x, variant=y, difference=y-x if None not in (x, y) else None)
    write_json(out/f"{name}.json", data)


def main(selection):
    source_summary()
    runs = {}
    for mesh in MESHES if selection == "both" else (selection,):
        cases = PRINCIPAL+EXTRAS if mesh == "main" else PRINCIPAL
        runs[mesh] = {c:analyze(c,mesh) for c in cases}
        response(mesh, runs[mesh])
        if mesh == "main":
            for case in EXTRAS:
                difference(directory(case),"baseline_comparison",runs[mesh]["baseline"],runs[mesh][case])
    if selection == "both":
        for case in PRINCIPAL:
            difference(directory(case),"refinement_comparison",runs["main"][case],runs["refinement"][case])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", choices=(*MESHES,"both"), default="both")
    main(parser.parse_args().mesh)
