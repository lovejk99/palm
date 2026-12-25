"""Analyze the two finished coupled runs independently of plotting and extraction."""
import argparse

import numpy as np

from comparison import (PANELS, compare, curve, inventory, markers, metrics,
                        reference, sample, zr_features)
from diagnostics import completed, heat_balance, kks_checks, snapshot
from heat import (CASES, OUT, POWER, RADIUS, SENSITIVITIES, chemical_divisor,
                  controls, directory, initial_c, read, table, write_json)
from kinetics import FLUX_HEADER, flux_table
from thermodynamics import alpha_beta_switch


def fields(data):
    c, t, phi = data["c"], data["T"], data["phi"]
    beta = (1-phi)*alpha_beta_switch(t)
    return dict(u=data["x"]/RADIUS, r_m=data["x"], r_um=data["x"]*1e6, c=c, T_K=t,
                k_W_m_K=data["k"], phi=phi, eta_alpha=1-phi-beta, eta_beta=beta,
                c_alpha_beta=data["c_alpha_beta"], c_gamma=data["c_gamma"], w=data["w"])


def compare_sources(out, final):
    u = final["u"]
    report = {key: compare(out/f"fig{panel}_comparison.csv", u, final[key], *curve(key))
              for key, panel in PANELS.items()}
    pie = reference("fig5a_pie")
    sample_c = sample(u, final["c"], pie["u"])
    d = sample_c-pie["c"]
    table(out/"pie_comparison.csv", u=pie["u"], r_m=pie["r_m"], PALM=sample_c,
          experimental=pie["c"], difference=d)
    report["PIE"] = dict(count=len(d), mean_signed=d.mean(), point_rmse=np.sqrt(np.mean(d*d)))
    return report


def analyze(case):
    out = directory(case)
    history, saved, solver = completed(case)
    checks, profiles, extrema, heat = {}, [], [], []
    for i, row in enumerate(history):
        data = snapshot(case, i, row)
        k, ca, cg = data["k"], data["c_alpha_beta"], data["c_gamma"]
        extrema.append([k.min(), k.max(), ca.min(), ca.max(), cg.min(), cg.max()])
        heat.append(heat_balance(data, row["burnup"]))
        if i not in saved:
            continue
        f = fields(data)
        profiles.append(dict(time_s=np.full_like(k, row["time"]),
                             burnup=np.full_like(k, row["burnup"]), **f))
        checks[str(int(saved[i]))] = dict(profile_index=i, burnup=row["burnup"],
            center_c=f["c"][0], center_T_K=f["T_K"][0], center_k_W_m_K=k[0],
            center_phi=f["phi"][0], mean_c=inventory(f["u"], f["c"]),
            gamma_075=markers(f["u"], f["phi"], .75, True),
            alpha_beta_equality=markers(f["u"], f["eta_alpha"]-f["eta_beta"], 0),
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
    flux = flux_table(data, chemical_divisor=chemical_divisor(case))
    if not np.isfinite(flux).all():
        raise ValueError("Nonfinite flux")
    np.savetxt(out/"final_flux.csv", flux, delimiter=",", header=FLUX_HEADER, comments="")
    mean = history["mass"]/(np.pi*RADIUS**2)
    drift = mean-mean[0]
    times, b = history["time"], history["burnup"]
    ranges = {key: history[key] for key in ("c_min", "c_max", "T_min", "T_max", "phi_min", "phi_max")}
    for name, values in zip(("k_min", "k_max", "ca_min", "ca_max", "cg_min", "cg_max"),
                            np.array(extrema).T):
        ranges[name] = values
    table(out/"thermal_history.csv", time_s=times, dt_s=np.diff(times, prepend=0), burnup=b,
          center_c=history["center_c"], center_T_K=history["center_T"], mean_c=mean,
          drift=drift, **ranges)
    expected = POWER*(1-b)
    power, outward = history["linear_power"], history["outward_power"]
    table(out/"heat_balance.csv", time_s=times, burnup=b, expected_W_m=expected,
          source_W_m=power, source_minus_expected_W_m=power-expected, outward_W_m=outward,
          outward_minus_expected_W_m=outward-expected,
          **{key: [item[key] for item in heat] for key in heat[0]})
    report = dict(case=case, nx=controls(case)[0], solver=solver, coupled=checks,
        initial_inventory=mean[0], final_inventory=mean[-1], max_abs_mean_drift=max(abs(drift)),
        max_relative_drift=max(abs(drift))/initial_c(case),
        all_step_extrema={key: (v.min() if key.endswith("min") else v.max()) for key, v in ranges.items()},
        max_source_error_W_m=max(abs(power-expected)), final_outward_W_m=outward[-1],
        max_abs_reaction_error_W_m=max(abs(h["reaction_minus_power_W_m"]) for h in heat),
        final_zr=zr_features(final["u"], final["c"]), comparisons=compare_sources(out, final))
    write_json(out/"summary.json", report)
    print(case, solver, "final center c,T,k,phi", [float(final[key][0]) for key in PANELS])
    return final


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review", action="store_true",
                        help="Analyze the three sensitivity runs and compiled material probes only")
    if parser.parse_args().review:
        from review import report
        for case in SENSITIVITIES:
            analyze(case)
        report()
        return
    coarse, fine = (analyze(case) for case in CASES)
    u = fine["u"]
    changes = {key: fine[key]-sample(coarse["u"], coarse[key], u) for key in PANELS}
    table(OUT/"refinement_comparison.csv", u=u, r_m=u*RADIUS, **changes)
    write_json(OUT/"refinement_comparison.json", {key: dict(center=d[0], **metrics(u, d))
                                                 for key, d in changes.items()})


if __name__ == "__main__":
    main()
