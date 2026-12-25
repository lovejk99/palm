"""Analyze all six saved Step 2.1 solves and the two Jung comparisons, without execution."""
import csv

import numpy as np

from diagnostics import (completed, heat_balance, heat_drop, radial_rms, uniform_grid,
                         visible_curves)
from heat import (CASES, CONSTANT_K, MESHES, OUT, POWER, PUBLISHED, QDOT, RADIUS,
                  SURFACE, folder, source, write_json)


def columns(path, **data):
    np.savetxt(path, np.column_stack(list(data.values())), header=",".join(data),
               delimiter=",", comments="", fmt="%.16g")


def records(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare_paper(case, directory, u, t, x, k):
    paper = source(case, "b")
    original = source(case, "c")
    # Use every joint breakpoint. Never extend the paper temperature curve to R.
    end = paper["u"][-1]
    grid = np.union1d(u[u < end], paper["u"])
    calculated = np.interp(grid, u, t)
    published = np.interp(grid, paper["u"], paper["T_K"])
    delta = calculated - published
    columns(directory / "paper_comparison.csv", u=grid, r_m=RADIUS*grid,
            PALM_K=calculated, fig5b_K=published, PALM_minus_fig5b_K=delta)
    # This comparison uses only raw visible data, independent of either mesh.
    v, drop, ref_drop = visible_curves(original, paper)
    if directory == folder(case, MESHES[0]):
        columns(directory / "visible_comparison.csv", u=v, r_m=RADIUS*v,
                integral_drop_K=drop, fig5b_drop_K=ref_drop, difference_K=drop-ref_drop)
    # Isolate how much of the full-domain center rise comes from the final
    # unresolved annulus and from shifting just the last conductivity vertex.
    last = original["u"][-1]
    raw_drop = heat_drop(original["u"], original["k_W_m_K"], np.array([0., last]))[0]
    model = heat_drop(x, k, np.array([0., last, 1.]))
    return dict(
        fig5b_center_K=published[0], fig5b_last_K=published[-1], fig5b_vertices=len(paper),
        u_start=grid[0], u_end=end, coverage=end-grid[0], center_difference_K=delta[0],
        rms_K=radial_rms(grid, delta), max_abs_K=max(abs(delta)),
        u_max_abs=grid[np.argmax(abs(delta))],
        visible=dict(u_b=v[-1], coverage=v[-1]-v[0], integral_drop_K=drop[0],
                     fig5b_drop_K=ref_drop[0], difference_K=drop[0]-ref_drop[0],
                     rms_K=radial_rms(v, drop-ref_drop), max_abs_K=max(abs(drop-ref_drop))),
        fig5c=dict(vertices=len(original), clipped=int((original["visible"] == 0).sum()),
                   u_last=last, unresolved_width_um=(1-last)*RADIUS*1e6,
                   drop_to_last_original_K=raw_drop,
                   last_knot_shift_effect_to_original_end_K=model[0]-model[1]-raw_drop,
                   model_outer_annulus_drop_K=model[1],
                   model_drop_above_visible_limit_K=heat_drop(x, k, np.array([v[-1], 1.]))[0]))


def analyze(case, nx):
    directory = folder(case, nx)
    u, t, x, k, row = completed(case, nx)
    reference = SURFACE + heat_drop(x, k, u)
    grid, ki, ti = uniform_grid(x, k)
    columns(directory / "integral_profile.csv", u=grid, r_m=grid*RADIUS, k_W_m_K=ki, T_K=ti)
    columns(directory / "final_profile.csv", u=u, r_m=u*RADIUS, k_W_m_K=np.interp(u, x, k),
            T_K=t, integral_K=reference, PALM_minus_integral_K=t-reference)
    result = dict(case=case, nx=nx, qdot_W_m3=QDOT, k_center_W_m_K=k[0],
                  k_range_W_m_K=[min(k), max(k)], center_K=t[0], surface_K=t[-1],
                  rise_K=t[0]-SURFACE, T_range_K=[min(t), max(t)],
                  center_integral_K=reference[0], center_trapezoid_10001_K=ti[0],
                  center_minus_integral_K=t[0]-reference[0],
                  max_node_difference_K=max(abs(t-reference)),
                  heat=heat_balance(u, t, x, k, row))
    if case in PUBLISHED:
        result["paper"] = compare_paper(case, directory, u, t, x, k)
    else:
        exact = SURFACE + POWER/(4*np.pi*CONSTANT_K)*(1-u**2)
        result.update(analytic_center_K=exact[0], max_node_minus_analytic_K=max(abs(t-exact)))
    write_json(directory / "summary.json", result)
    print(f"{case:14s} {nx}  PALM {t[0]:.8f} K   integral {reference[0]:.8f} K")
    return result, u, t


def main():
    summaries, balances, refinement, profiles = {}, [], [], {}
    for case in CASES:
        runs = [analyze(case, n) for n in MESHES]
        summaries[case] = {str(res["nx"]): res for res, _, _ in runs}
        balances.extend(dict(case=case, nx=res["nx"], **res["heat"]) for res, _, _ in runs)
        (_, coarse_u, coarse), (_, fine_u, fine) = runs
        diff = fine - np.interp(fine_u, coarse_u, coarse)
        refinement.append(dict(case=case, center_1000_K=coarse[0], center_2000_K=fine[0],
            fine_minus_coarse_center_K=diff[0], rms_K=radial_rms(fine_u, diff),
            max_abs_K=max(abs(diff)), u_max_abs=fine_u[np.argmax(abs(diff))]))
        profiles["u"] = fine_u
        profiles[case + "_K"] = diff
    columns(OUT / "refinement_profile.csv", **profiles)
    records(OUT / "heat_balance.csv", balances)
    records(OUT / "refinement_comparison.csv", refinement)
    write_json(OUT / "verification.json", summaries)


if __name__ == "__main__":
    main()
