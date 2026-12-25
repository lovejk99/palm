"""Independent checks on the attainable red profiles and the one-factor experiments."""
import json

import numpy as np

from comparison import PANELS, curve, markers, metrics, sample, zr_features
from heat import (B_END, M_U, M_ZR, OUT, POWER, PROBES, RADIUS, REVIEW, ROOT, SENSITIVITIES,
                  TS, checkpoints, conductivity, digest, directory, homogeneous_profile, primitive,
                  read, table, weight_fraction, write_json)
from thermodynamics import VM, energy

FINAL_POWER = POWER*(1-B_END)


def material_probes():
    """Compare actual PALM property outputs with Python at the identical states."""
    measurements = {}
    for key, (c, t) in PROBES.items():
        out = REVIEW/"materials"/key
        info = json.loads((out/"execution.json").read_text())
        history, profile = out/"probe.csv", out/info["final_name"]
        if not (info["completed"] and digest(profile) == info["final_sha256"]
                and digest(history) == info["history_sha256"]
                and all(digest(ROOT/f) == h for f, h in info["input_sha256"].items())):
            raise ValueError(f"Stale material probe {key}")
        data, values = read(profile), read(history)
        if (len(data) != 2 or len(values) != 1 or values["time"][0] != 0
                or abs(values["burnup"][0]-B_END) > 1e-12
                or not np.allclose(data["c"], c, rtol=0, atol=1e-13)
                or not np.allclose(data["T"], t, rtol=0, atol=1e-10)):
            raise ValueError(f"Incorrect state in material probe {key}")
        if key == "published_center":
            if c != curve("c")[1][0] or t != curve("T_K")[1][0]:
                raise ValueError("Probe does not correspond to the extracted center")
        k = values["conductivity_W_m_K"][0]
        measurements[key] = dict(c=c, T_K=t, PALM_W_m_K=k, python_W_m_K=conductivity(c, t),
                                 difference_W_m_K=k-conductivity(c, t),
                                 power_W_m=values["power_W_m"][0])
    return measurements


def integrate_temperature(u, k, outer_T):
    """Apply radial heat balance from the last common point inward, with k prescribed."""
    if np.any(k <= 0) or not np.all(np.isfinite(k)) or np.any(np.diff(u) <= 0):
        raise ValueError("Invalid heat quadrature data")
    slope = FINAL_POWER/(2*np.pi)*u/k
    drops = np.diff(u)*(slope[1:]+slope[:-1])/2
    return outer_T+np.r_[np.cumsum(drops[::-1])[::-1], 0.]


def heat_at_fixed_composition(u, c, outer_T):
    """Evaluate k0(c,T) at the current iterate, keeping only the outer T fixed."""
    t = np.full_like(u, float(outer_T))
    for _ in range(50):
        updated = integrate_temperature(u, conductivity(c, t), outer_T)
        if max(abs(t-updated)) < 1e-10:
            return updated
        t = updated
    raise RuntimeError("Fixed-composition heat balance did not converge")


def fixed_profiles(points):
    """Same radial support and boundary temperature for both heat reconstructions."""
    a, b, d = (curve(field) for field in ("c", "T_K", "k_W_m_K"))
    stop = min(row[0][-1] for row in (a, b, d))
    u = np.unique(np.concatenate([np.linspace(0, stop, points)]+[
        x[x < stop] for x, _ in (a, b, d)]))
    c, t, k = (sample(x, y, u) for x, y in (a, b, d))
    by_k = integrate_temperature(u, k, t[-1])
    by_c = heat_at_fixed_composition(u, c, t[-1])
    return u, c, t, k, by_k, by_c


def constitutive_audit():
    u, c, t, k, by_k, by_c = fixed_profiles(10001)
    dense = conductivity(c, t)
    ceiling = conductivity(0., t)
    # Invert Eqs. (27)-(30) for mass fraction without clipping unphysical outputs.
    z = k-9.38e-6*t**2
    inferred_x = (17.5+.0154*t-z)/(1.61*z+17.5*2.23-.0154*.061*t)
    # Solve Eq. (31) for the infiltration level that would be needed at each radius.
    theta = t-273.15
    na = 93-.0581*theta+1.173e-5*theta**2
    gain = 3*dense*(na-dense)/(1.163*dense+1.837*na)
    if np.any(gain <= 0):
        raise ValueError("Cannot invert the sodium correction at these states")
    required_na = (k-dense)/gain
    # Literal numeric substitution in (34)-(35) with g/mol is dimensionally inconsistent.
    # It is deliberately separate from the mass conversion used for all solves.
    x_literal = (c/M_U)/(1-c*(1/M_ZR-1/M_U))
    def from_mass(x):
        return (17.5*(1-2.23*x)+.0154*t*(1+.061*x))/(1+1.61*x)+9.38e-6*t**2
    alternatives = {"dense": dense, "literal_g_mol": from_mass(x_literal),
                    "atom_as_mass": from_mass(c), "zero_Zr": ceiling,
                    "sodium_05": dense+.05*gain, "sodium_50": dense+.50*gain}
    table(REVIEW/"constitutive_comparison.csv", u=u, r_m=RADIUS*u, c=c, T_K=t,
          W_Zr=weight_fraction(c), fig5c_W_m_K=k, inferred_W_Zr=inferred_x,
          inferred_P_Na=required_na, **{key+"_W_m_K": v for key, v in alternatives.items()})
    table(REVIEW/"temperature_comparison.csv", u=u, r_m=RADIUS*u, fig5b_K=t,
          from_fig5c_K=by_k, from_fig5a_k0_K=by_c, delta_prescribed_K=by_k-t,
          delta_constitutive_K=by_c-t)
    comparison = {name: dict(center=value[0], **metrics(u, value-k))
                  for name, value in alternatives.items()}
    gaps = k-ceiling
    crossings = markers(u, gaps, 0)
    ends = np.array([0., *(point["u"] for point in crossings), u[-1]])
    above = sample(u, gaps, (ends[1:]+ends[:-1])/2) > 0
    fraction = np.sum(np.diff(ends)[above])/u[-1]
    fine_k, fine_c = fixed_profiles(20001)[-2:]
    published = zr_features(*curve("c"))
    return dict(coverage=u[-1], crossings=crossings, share_above_ceiling=fraction,
                largest_excess_W_m_K=gaps.max(), inferred_center_mass_fraction=inferred_x[0],
                implied_sodium_range=[required_na.min(), required_na.max()],
                center_min_K=homogeneous_profile(0., B_END, 0.),
                power_max_at_fig5b_W_m=4*np.pi*primitive(t[0], 0.),
                inventory_max=published["inventory_contribution"]+1-published["area_coverage"],
                results_W_m_K=comparison, outer_T_K=t[-1], fig5b_center_K=t[0],
                from_fig5c_K=by_k[0], from_fig5a_k0_K=by_c[0],
                from_fig5c_delta_K=metrics(u, by_k-t), from_fig5a_k0_delta_K=metrics(u, by_c-t),
                center_change_finer_grid_K=[fine_k[0]-by_k[0], fine_c[0]-by_c[0]])


def appendix_check():
    """Isolate the unary contribution to f'_ab - f'_gamma at the unchanged initial state."""
    a = read(OUT/"initial_conditions.csv")
    t = a["T"]
    ca, cg = a["c_alpha_beta"], a["c_gamma"]
    existing = VM*(energy("alpha_beta", ca, t)[1]-energy("gamma", cg, t)[1])
    # Jung Appendix A.1, A.2 as printed (ln(T) without a prefactor T).
    # The Zr unary functions cancel by A.4. The +38000 in Eq. (23) stays in both.
    gu_a = (-8407.734+130.955151*t-26.9182*np.log(t)+1.25156e-3*t**2
            -4.42605e-6*t**3+38568/t)
    gu_g = (-752.767+131.5381*t-27.5152*np.log(t)-8.35595e-3*t**2
            +.967907e-6*t**3+204611/t)
    # At c_i=1/2 all mixing derivatives vanish except -4992.02639/2 in gamma.
    adopted_unary = VM*(energy("alpha_beta", .5, t)[1]-energy("gamma", .5, t)[1]) \
                     - 38000 - 4992.02639/2
    printed = existing+gu_g-gu_a-adopted_unary
    table(REVIEW/"appendix_comparison.csv", u=a["r_m"]/RADIUS, T_K=t,
          adopted_gap_J_mol=existing, literal_gap_J_mol=printed)
    return dict(adopted_max_abs_J_mol=max(abs(existing)), printed_center_J_mol=printed[0],
                printed_min_J_mol=min(printed), printed_max_J_mol=max(printed))


def report():
    """Use the saved main analysis and the three new coupled analyses."""
    records = []
    for case in ("main", *SENSITIVITIES):
        out = directory(case)
        report = json.loads((out/"summary.json").read_text())
        last = report["coupled"][str(int(checkpoints(case)[-1]))]
        if report["case"] != case or abs(last["burnup"]-B_END) > 1e-12:
            raise ValueError(f"Unexpected case or burnup in {out}")
        records.append(dict(case=case, solver=report["solver"], initial=report["initial_inventory"],
                            final=report["final_inventory"], max_drift=report["max_abs_mean_drift"],
                            center={k:last[k] for k in ("center_c", "center_T_K", "center_k_W_m_K",
                                                        "center_phi")},
                            rms={k:report["comparisons"][k]["rms"] for k in PANELS}))
    output = dict(material_probes=material_probes(), audit=constitutive_audit(),
                  appendix=appendix_check(), cases=records)
    write_json(REVIEW/"diagnosis.json", output)
    print("Review written to", REVIEW/"diagnosis.json")
