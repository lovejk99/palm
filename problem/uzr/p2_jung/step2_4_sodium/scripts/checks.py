"""Independent heat tests using completed fresh solves and published fixed states."""
import json
import numpy as np

from comparison import PANELS, curve, image_markers, markers, metrics, raster_segments, regions, sample
from heat import (B_END, OUT, POWER, PRINCIPAL, RADIUS, TS, controls, directory, digest,
                  homogeneous_profile, initial_c, materials, porosity, read, reduction,
                  runs, table, target, weight_fraction, write_json)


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


def integrate(u, k, outer):
    """Use common boundary data, with no extension of the clipped paths."""
    slope = POWER*(1-B_END)/(2*np.pi)*u/k
    if not np.all(np.isfinite(slope) & (k > 0)) or np.any(np.diff(u) <= 0):
        raise ValueError("Invalid radial heat data")
    drops = np.diff(u)*(slope[1:]+slope[:-1])/2
    return outer + np.r_[np.cumsum(drops[::-1])[::-1], 0.]


def fixed(case):
    """Apply the printed law to published profiles, independently of PALM fields."""
    paths = [curve(case, key) for key in PANELS]
    end = min(x[-1] for x, _ in paths)
    u = np.unique(np.concatenate([np.linspace(0, end, 10001)]+[
        x[x < end] for x, _ in paths]))
    c, t, source, phi = (sample(a, b, u) for a, b in paths)
    m = materials(case, c, t, phi, B_END)
    k, dry = m["k"], m["k_dry"]
    # Eq. (31) is affine in the sodium level. Invert it pointwise as a
    # consistency diagnostic only. No results are fed back to the model.
    slope = (k-dry)/target(case)
    if np.any(slope == 0):
        raise ValueError("Cannot invert the sodium factor at equal conductivities")
    inferred = (source-dry)/slope
    scaled = dry + slope*m["P"]*target(case)
    # k increases with k0 when k0 <= k_Na and p <= 1-P. The dense
    # correlation is largest for zero Zr, at the same T, phi and p.
    ceiling = materials(case,0.,t,phi,B_END)
    if np.any(ceiling["k0"] > m["k_Na"]) or np.any(target(case) > 1-m["P"]):
        raise ValueError("Conductivity bound hypotheses do not hold")
    excess = source-ceiling["k"]
    edges = np.array([0., *(p["u"] for p in markers(u,excess,0.)), end])
    positive = sample(u,excess,(edges[:-1]+edges[1:])/2)>0
    by_source = integrate(u, source, t[-1])
    by_law = t.copy()
    for _ in range(50):
        k_iter = materials(case, c, by_law, phi, B_END)["k"]
        updated = integrate(u, k_iter, t[-1])
        if max(abs(updated-by_law)) < 1e-10:
            by_law = updated
            break
        by_law = updated
    else:
        raise RuntimeError("Heat balance at fixed composition and phase did not converge")
    table(directory(case)/"fixed_state_comparison.csv", u=u, r_m=u*RADIUS, c=c, T_K=t,
          phi=phi, W_Zr=weight_fraction(c), **m, source_W_mm_K=source/1000,
          source_W_m_K=source, difference_W_m_K=k-source, inferred_p=inferred,
          scaled_p_k=scaled, upper_W_m_K=ceiling["k"], prescribed_k_T_K=by_source, fixed_state_T_K=by_law)
    return dict(target=target(case), source_center_c=c[0], source_center_K=t[0],
                source_center_phi=phi[0], source_center_k=source[0], dry_center_k=dry[0],
                center={key:v[0] for key,v in m.items()}, center_gap=k[0]-source[0],
                conductivity_difference=metrics(u,k-source), dry_difference=metrics(u,dry-source),
                scaled_by_P_difference=metrics(u,scaled-source), outer_T_K=t[-1],
                upper=dict(fraction_exceeded=np.sum(np.diff(edges)[positive])/end,
                           max_excess=max(excess), last=ceiling["k"][-1], source_last=source[-1]),
                inferred_p=dict(center=inferred[0], mid=sample(u,inferred,.5),
                                min=min(inferred), max=max(inferred)),
                from_paper_k_center_K=by_source[0], from_fixed_state_center_K=by_law[0],
                from_paper_k_minus_T=metrics(u,by_source-t), from_fixed_state_minus_T=metrics(u,by_law-t),
                source_regions=regions(*paths[0], *paths[1], *paths[3]))


def repeated_baseline(field):
    x, y = curve("baseline", field, 5)
    u, v = curve("baseline", field, 6)
    z = np.union1d(x,u)
    z = z[z <= min(x[-1],u[-1])]
    return metrics(z, sample(x,y,z)-sample(u,v,z))


def compare_sources(field):
    """Use identical visible Fig. 3b intervals for both vector paths."""
    pieces, gaps = [], {"baseline": [], "p30": []}
    vectors = {key:curve(key,field) for key in gaps}
    end = min(x[-1] for x, _ in vectors.values())
    for part in raster_segments(field):
        lo, hi = part["u"][0], min(end, part["u"][-1])
        u = np.unique(np.concatenate([part["u"], [hi], *[x for x,y in vectors.values()]]))
        u = u[(u >= lo) & (u <= hi)]
        value = sample(part["u"],part[field],u)
        columns = [u, np.full_like(u,part["segment"][0]),value]
        for key, (x,y) in vectors.items():
            v = sample(x,y,u)
            columns.extend((v,value-v))
            gaps[key].append(metrics(u,value-v))
        pieces.append(np.column_stack(columns))
    labels = ("u","segment","fig3b","baseline","minus_baseline","p30","minus_p30")
    table(OUT/f"fig3b_source_{field}.csv", **dict(zip(labels,np.concatenate(pieces).T)))
    report = {}
    for key,parts in gaps.items():
        span = sum(p["coverage"] for p in parts)
        report[key] = dict(coverage=span, rms=np.sqrt(
            sum(p["coverage"]*p["rms"]**2 for p in parts)/span))
    return report


def main():
    results = dict(fixed={case: fixed(case) for case in PRINCIPAL},
                   duplicate_fig5_minus_6={key: repeated_baseline(key) for key in PANELS},
                   fig3b=image_markers(), fresh={},
                   fig3b_against_fig5={k:compare_sources(k) for k in ("c","phi")})
    for case, mesh in runs():
        results["fresh"].setdefault(mesh, {})[case] = fresh(case, mesh)
    write_json(OUT/"verification.json", results)
    for case, row in results["fixed"].items():
        print(case, "published and calculated center k", row["source_center_k"], row["center"]["k"])


if __name__ == "__main__":
    main()
