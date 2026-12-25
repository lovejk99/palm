"""Analyze saved Step 2.5 profiles, DP-11 controls and numerical sensitivities."""
import argparse
import csv

import numpy as np

from comparison import PROFILES, compare_raster, inventory, metrics, reference, regions, sample
from diagnostics import completed, heat_balance, kks_checks, snapshot
from heat import (B_END, CASES, EXTRAS, MESHES, POWER, RADIUS, TS, controls, directory,
                  initial_c, materials, read, reduction, table, target, write_json)
from kinetics import FLUX_HEADER, flux_table
from thermodynamics import alpha_beta_switch

PROPERTIES = ("mean_porosity", "mean_reduction", "mean_k", "mean_k0",
              "mean_P_Na", "mean_P_c", "mean_k_Na")
FIELDS = (*PROFILES, "T_K", "k_W_m_K", "P", "P_c", "k0_W_m_K", "k_over_k0")


def fields(d):
    phi, t = d["phi"], d["T"]
    beta = (1-phi)*alpha_beta_switch(t)
    return dict(u=d["x"]/RADIUS, r_m=d["x"], r_um=d["x"]*1e6, c=d["c"], T_K=t,
                k_W_m_K=d["k"], k0_W_m_K=d["k0"], P=d["P"],
                k_over_k0=d["k"]/d["k0"], imposed_ratio=reduction(d["P"])*d["P_c"],
                P_c=d["P_c"], P_Na=d["P_Na"], k_Na_W_m_K=d["k_Na"], k_dry_W_m_K=d["k_dry"],
                phi=phi, eta_alpha=1-phi-beta, eta_beta=beta,
                c_alpha_beta=d["c_alpha_beta"], c_gamma=d["c_gamma"], w=d["w"])


def compare_sources(out, final):
    u = final["u"]
    report = {k:compare_raster(out/f"fig4_{k}_comparison.csv",k,u,final[k]) for k in PROFILES}
    for key in ("c","phi"):
        data = read(out/f"fig4_{key}_comparison.csv")
        report[key]["samples"] = {side:{k:row[k] for k in ("u","PALM","source","difference")}
                                  for side,row in (("first",data[0]),("last",data[-1]))}
    pie = reference("pie")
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
    ramp = np.minimum(b/.01, 1.)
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
        comparisons=compare_sources(out, final))
    write_json(out/"summary.json", report)
    print(case, mesh, solver["accepted_steps"], "steps,", solver["cutbacks"], "cutbacks, final",
          [float(final[key][0]) for key in ("c","T_K","k_W_m_K","phi")], flush=True)
    return final, report


def write_rows(path, rows):
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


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


def response(mesh, runs):
    rows = []
    for case,(f,info) in runs.items():
        m = info["regions"]
        lo,ab = m["interior_minimum"], m["alpha_beta_equality"]
        rows.append(dict(case=case, elements=info["nx"], end_time_s=info["solver"]["end_time_s"],
            accepted=info["solver"]["accepted_steps"],cutbacks=info["solver"]["cutbacks"],
            c0=info["initial_inventory"],sodium=info["sodium"],
            center_c=f["c"][0], center_T_K=f["T_K"][0], center_rise_K=f["T_K"][0]-TS,
            center_k=f["k_W_m_K"][0],center_phi=f["phi"][0],center_P=f["P"][0],center_P_c=f["P_c"][0],
            gamma_edge_u=m["central_gamma_u"],alpha_beta_u=ab[0]["u"] if ab else None,
            min_c=lo["c"] if lo else None,min_u_left=lo["u_span"][0] if lo else None,
            min_u_right=lo["u_span"][1] if lo else None,depleted_width_u=m["depleted_width_u"],
            c_at_095=sample(f["u"],f["c"],.95),surface_c=f["c"][-1],
            drift=info["max_abs_mean_drift"],
            **{key+"_rms":info["comparisons"][key]["rms"] for key in PROFILES},
            pie_rms=info["comparisons"]["PIE"]["point_rmse"]))
    write_rows(directory("baseline",mesh)/"response.csv",rows)


def dry_comparison(wet, dry):
    """Separate the direct change from the change due to redistribution."""
    out = directory("baseline")
    if not np.array_equal(wet["u"],dry["u"]):
        raise ValueError("Wet and dry meshes differ")
    k1 = materials("baseline",dry["c"],dry["T_K"],dry["phi"],B_END)["k"]
    direct = k1-dry["k_W_m_K"]
    feedback = wet["k_W_m_K"]-k1
    changes = {k:wet[k]-dry[k] for k in FIELDS}
    table(out/"dry_comparison.csv",u=wet["u"],r_m=wet["r_m"],direct_k=direct,
          feedback_k=feedback,**changes)
    histories = [read(directory(case)/"dp11.csv") for case in ("baseline","dry")]
    a,b = [h[h["burnup"]<=.010+1e-13] for h in histories]
    same = np.array_equal(a["time"],b["time"])
    report = dict(identical_times_through_first_knot=same,
                  history_max_abs={key:max(abs(a[key]-b[key])) for key in a.dtype.names} if same else {},
                  **{key:dict(center=v[0],**metrics(wet["u"],v))
                     for key,v in dict(changes,direct_k=direct,feedback_k=feedback).items()})
    write_json(out/"dry_comparison.json",report)


def main(selection):
    pairs = {}
    for mesh in MESHES if selection=="both" else (selection,):
        cases = CASES if mesh=="main" else ("baseline",)
        results = {c:analyze(c,mesh) for c in cases}
        response(mesh,results)
        pairs[mesh] = results["baseline"]
        if mesh=="main":
            for case in EXTRAS:
                difference(directory(case),"baseline_comparison",pairs[mesh],results[case])
            dry_comparison(pairs[mesh][0],results["dry"][0])
    if selection=="both":
        difference(directory("baseline"),"refinement_comparison",pairs["main"],pairs["refinement"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh",choices=(*MESHES,"both"),default="both")
    main(parser.parse_args().mesh)
