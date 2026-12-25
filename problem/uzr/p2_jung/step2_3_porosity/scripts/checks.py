"""Independent heat tests using completed fresh solves and published fixed states."""
import json
import numpy as np

from comparison import curve, markers, metrics, regions, sample
from heat import (B_END, CASES, C0, CONSTANTS, MESHES, OUT, POWER, RADIUS, TS,
                  conductivity, directory, digest, homogeneous_profile, porosity, read,
                  reduction, table, weight_fraction, write_json)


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
    if (row["time"] != 1 or len(t) != MESHES[mesh][0]+1
            or not np.allclose(x, np.linspace(0, RADIUS, len(x)), rtol=0, atol=1e-15)
            or not np.allclose(start["T"], TS+90*(1-x/RADIUS), rtol=0, atol=1e-9)
            or not np.allclose(raw["c"], C0, rtol=0, atol=1e-13)
            or not np.allclose(raw["phi"], .5-.1*x/RADIUS, rtol=0, atol=1e-13)
            or abs(row["linear_power"]-POWER) > 1e-6 or abs(row["center_T"]-t[0]) > 1e-8):
        raise ValueError(f"Wrong fresh conditions in {root}")
    p = porosity(case, raw["phi"], 0.)
    exact = homogeneous_profile(x, p)
    table(root/"fresh_comparison.csv", u=x/RADIUS, r_m=x, P=p,
          PALM_K=t, integral_K=exact, difference_K=t-exact)
    return dict(fresh_P=p[0], center_K=t[0], integral_center_K=exact[0],
                max_abs_K=max(abs(t-exact)), source_W_m=row["linear_power"],
                mean_reduction=row["mean_reduction"], predicted_ratio=reduction(p[0]))


def integrate(u, k, outer):
    """Use common boundary data, with no extension of the clipped paths."""
    slope = POWER*(1-B_END)/(2*np.pi)*u/k
    if not np.all(np.isfinite(slope) & (k > 0)) or np.any(np.diff(u) <= 0):
        raise ValueError("Invalid radial heat data")
    drops = np.diff(u)*(slope[1:]+slope[:-1])/2
    return outer + np.r_[np.cumsum(drops[::-1])[::-1], 0.]


def fixed(case):
    """No coupled fields enter this analysis. Compare k at the paper's own c and T."""
    x, tx, kx = (curve(case, key) for key in ("c", "T_K", "k_W_m_K"))
    end = min(z[0][-1] for z in (x, tx, kx))
    u = np.unique(np.concatenate([np.linspace(0, end, 10001)]+[
        v[v < end] for v, _ in (x, tx, kx)]))
    c, t, source = (sample(a, b, u) for a, b in (x, tx, kx))
    factor = reduction(CASES[case])
    k0 = conductivity(c, t)
    dry = k0*factor
    ceiling = conductivity(0., t)*factor
    by_source = integrate(u, source, t[-1])
    by_dry = t.copy()
    for _ in range(50):
        updated = integrate(u, factor*conductivity(c, by_dry), t[-1])
        if max(abs(updated-by_dry)) < 1e-10:
            by_dry = updated
            break
        by_dry = updated
    else:
        raise RuntimeError("Heat balance at fixed composition did not converge")
    table(directory(case)/"fixed_state_comparison.csv", u=u, r_m=u*RADIUS, c=c, T_K=t,
          W_Zr=weight_fraction(c), k0_W_m_K=k0, fig5c_W_mm_K=source/1000,
          fig5c_W_m_K=source, dry_W_m_K=dry, difference_W_m_K=dry-source,
          upper_W_m_K=ceiling, prescribed_k_T_K=by_source, fixed_c_T_K=by_dry)
    diff = source-ceiling
    edges = np.array([0., *(point["u"] for point in markers(u, diff, 0)), end])
    positive = sample(u, diff, (edges[:-1]+edges[1:])/2) > 0
    return dict(P=CASES[case], reduction=factor, source_center_c=c[0], source_center_K=t[0],
                source_center_k=source[0], dry_center_k=dry[0], center_gap=dry[0]-source[0],
                conductivity_difference=metrics(u, dry-source), outer_T_K=t[-1],
                fraction_above_upper_bound=np.sum(np.diff(edges)[positive])/end,
                max_excess_over_bound_W_m_K=max(diff), from_paper_k_center_K=by_source[0],
                from_fixed_c_center_K=by_dry[0], from_paper_k_minus_T=metrics(u, by_source-t),
                from_fixed_c_minus_T=metrics(u, by_dry-t),
                source_regions=regions(*x, *tx, *curve(case, "phi")))


if __name__ == "__main__":
    results = dict(fixed={case: fixed(case) for case in CONSTANTS},
                   fresh={m: {c: fresh(c, m) for c in CASES} for m in MESHES})
    write_json(OUT/"verification.json", results)
    for case, row in results["fixed"].items():
        print(case, "published and calculated center k", row["source_center_k"], row["dry_center_k"])
