"""Check fresh heat solves and the implications of the DP-11 steady heat model."""
import json

import numpy as np

from comparison import image_markers, metadata, reference
from heat import (B_END, OUT, POWER, RADIUS, TS, controls, conductivity, correction,
                  digest, directory, homogeneous_profile, initial_c, porosity, read,
                  reduction, runs, sodium_conductivity, table, target, write_json)


def fresh(case, mesh):
    root = directory(case, mesh)/"heat_checks"
    info = json.loads((root/"execution.json").read_text())
    if (not info["completed"] or info["final_name"] != "fresh_profile_0001.csv"
            or digest(root/"fresh.csv") != info["history_sha256"]
            or digest(root/info["final_name"]) != info["final_sha256"]):
        raise ValueError(f"Incomplete or stale heat solve: {root}")
    raw = read(root/info["final_name"])
    start = read(root/"fresh_profile_0000.csv")
    row = read(root/"fresh.csv")[-1]
    x, t = raw["x"], raw["T"]
    if (row["time"] != 1 or len(t) != controls(case, mesh)[0]+1
            or not np.allclose(x, np.linspace(0, RADIUS, len(x)), rtol=0, atol=1e-15)
            or not np.allclose(start["T"], TS+90*(1-x/RADIUS), rtol=0, atol=1e-9)
            or not np.allclose(raw["c"], initial_c(case), rtol=0, atol=1e-13)
            or not np.allclose(raw["phi"], .5-.1*x/RADIUS, rtol=0, atol=1e-13)
            or abs(row["linear_power"]-POWER) > 1e-6 or abs(row["center_T"]-t[0]) > 1e-8):
        raise ValueError(f"Wrong fresh conditions in {root}")
    p = porosity(case, raw["phi"], 0.)
    exact = homogeneous_profile(x, p, c=initial_c(case))
    table(root/"fresh_comparison.csv", u=x/RADIUS, r_m=x, P=p,
          PALM_K=t, integral_K=exact, difference_K=t-exact)
    return dict(fresh_P=p[0], center_K=t[0], integral_center_K=exact[0],
                max_abs_K=max(abs(t-exact)), source_W_m=row["linear_power"],
                mean_reduction=row["mean_reduction"], predicted_ratio=reduction(p[0]))


def crossing_bound(t_star, level, u):
    """Bound k from above in the outer annulus between T_star and the surface.

    z=k0 increases with T and falls with Zr mass fraction. For z <= k_Na,
    k rises with z and k_Na, and falls with P, at these sodium levels.
    Use independent extrema for a conservative upper bound.
    """
    if not TS < t_star <= 1000. or not 0 <= level <= .5 or not 0 < u < 1:
        raise ValueError("Outside the bound's domain")
    power = POWER*(1-B_END)
    z = conductivity(0.,t_star)
    k_na = sodium_conductivity(TS)
    if z > sodium_conductivity(t_star) or level>=1-.4:
        raise ValueError("Conductivity monotonicity conditions not met")
    upper = z*reduction(.13)*correction(.13,level,k_na/z)
    rise = t_star-TS
    return dict(temperature_K=t_star, power_W_m=power, sodium=level,
                dense_upper_W_m_K=z,sodium_upper_W_m_K=k_na,upper_W_m_K=upper,
                minimum_crossing_u=np.sqrt(max(0.,1-4*np.pi*upper*rise/power)),
                tested_u=u, required_harmonic_k_W_m_K=power*(1-u**2)/(4*np.pi*rise),
                power_upper_at_tested_u_W_m=4*np.pi*upper*rise/(1-u**2))


def source_checks():
    markers = image_markers()
    info = metadata()
    # Include the outer pixel of the crossing bracket plus two horizontal pixels.
    # This tests the location most favorable to a low required conductivity.
    du = 2/(info["axes"]["x_px"][-1]-info["axes"]["x_px"][0])
    bounds = []
    for crossing in markers["alpha_beta"]:
        outer = crossing["bracket"][1]
        bounds.extend(crossing_bound(t,target("baseline"),u)
                      for t in (935.,935.15) for u in (outer,outer+du))
    u = np.linspace(.5,.95,451)
    power = POWER*(1-B_END)
    ceiling = crossing_bound(935.15,target("baseline"),.7)["upper_W_m_K"]
    table(OUT/"crossing_bound.csv",u=u,r_m=u*RADIUS,
          required_k_W_m_K=power*(1-u**2)/(4*np.pi*(935.15-TS)),
          allowed_upper_W_m_K=np.full_like(u,ceiling))
    # Common observed columns only. No imputation when a phase trace is hidden.
    rows = [reference(field) for field in ("phi","eta_alpha","eta_beta")]
    x = rows[0]["x_px"]
    for row in rows[1:]:
        x = np.intersect1d(x,row["x_px"])
    total = sum(a[name][np.searchsorted(a["x_px"],x)] for a,name in
                zip(rows,("phi","eta_alpha","eta_beta")))
    table(OUT/"source_phase_sum.csv",x_px=x,phase_sum=total,difference=total-1)
    return dict(markers=markers, bounds=bounds, common_phase_pixels=len(x),
                phase_sum_median_abs_error=np.median(abs(total-1)),
                phase_sum_max_abs_error=max(abs(total-1)),phase_sum_worst_pixel=x[np.argmax(abs(total-1))])


def main():
    OUT.mkdir(exist_ok=True)
    results = dict(source=source_checks(),fresh={})
    for case,mesh in runs():
        results["fresh"].setdefault(mesh,{})[case] = fresh(case,mesh)
    write_json(OUT/"verification.json",results)
    print(json.dumps(results["source"],indent=2,default=float))


if __name__=="__main__":
    main()
