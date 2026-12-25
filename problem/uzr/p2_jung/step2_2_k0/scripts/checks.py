"""Analyze the frozen tests and evaluate Jung's dense correlation at fixed paper states."""
import numpy as np

from comparison import compare, curve, markers, metrics, reference, sample, zr_features
from heat import (B_END, C0, CASES, M_U, M_ZR, OUT, POWER, RADIUS, TS, conductivity,
                  directory, homogeneous_profile, power_density, primitive, read,
                  table, weight_fraction, write_json)
from thermodynamics import paper_fields


def frozen(case, name, burnup):
    root = directory(case)/"heat_checks"
    p = read(root/f"{name}_profile_0001.csv")
    history = read(root/f"{name}.csv")
    initial = read(root/f"{name}_profile_0000.csv")
    x, t = p["x"], p["T"]
    if (history["time"][-1] != 1 or len(t) != CASES[case][0]+1
            or not np.allclose(x, np.linspace(0, RADIUS, len(t)), rtol=0, atol=1e-15)
            or not np.allclose(initial["T"], TS+90*(1-x/RADIUS), rtol=0, atol=1e-9)
            or abs(t[-1]-TS) > 1e-8 or abs(history["center_T"][-1]-t[0]) > 1e-8
            or abs(history["linear_power"][-1]-POWER*(1-burnup)) > 1e-6):
        raise ValueError("Stale or incomplete frozen heat calculation")
    exact = homogeneous_profile(x, burnup)
    residual = primitive(t)-power_density(burnup)/4*(RADIUS**2-x**2)
    table(root/f"{name}_comparison.csv", r_m=x, u=x/RADIUS, PALM_K=t, integral_K=exact,
          difference_K=t-exact, primitive_residual_W_m=residual)
    return dict(burnup=burnup, PALM_center_K=t[0], integral_center_K=exact[0],
                max_abs_K=max(abs(t-exact)), max_primitive_residual_W_m=max(abs(residual)),
                source_W_m=history["linear_power"][-1], outward_W_m=history["outward_power"][-1])


def sodium_probe(c, t):
    """Only a sensitivity at prescribed states. P=0 and p=0.05 in Eqs. 31–32."""
    theta = t-273.15
    k = conductivity(c, t)
    ratio = (93-.0581*theta+1.173e-5*theta**2)/k
    return k*(1-3*.05*(1-ratio)/(1.163+1.837*ratio))


def fixed_state():
    """No PALM profiles enter this evaluation."""
    xc, yc = curve("c")
    xt, yt = curve("T_K")
    xk, yk = curve("k_W_m_K")
    end = min(xc[-1], xt[-1], xk[-1])
    u = np.unique(np.r_[np.linspace(0, end, 10001), xc[xc < end], xt[xt < end], xk[xk < end]])
    c, t, k = (sample(x, y, u) for x, y in [(xc, yc), (xt, yt), (xk, yk)])
    dense = conductivity(c, t)
    trial = sodium_probe(c, t)
    table(OUT/"fixed_state_comparison.csv", u=u, r_m=u*RADIUS, c=c, T_K=t,
          W_Zr=weight_fraction(c), fig5c_W_mm_K=k/1000, fig5c_W_m_K=k,
          k0_W_m_K=dense, difference_W_m_K=dense-k, trial_p05_W_m_K=trial,
          trial_minus_paper_W_m_K=trial-k)
    return dict(center=dict(c=c[0], T_K=t[0], W_Zr=weight_fraction(c[0]), k0_W_m_K=dense[0],
                paper_W_m_K=k[0], delta_W_m_K=dense[0]-k[0], trial_p05_W_m_K=trial[0]),
                dry_W_m_K=metrics(u, dense-k), trial_p05_W_m_K=metrics(u, trial-k),
                zr=zr_features(xc, yc), gamma_075=markers(*curve("phi"), .75, True),
                T_93515=markers(xt, yt, 935.15))


def check_initial():
    u = np.linspace(0, 1, CASES["main"][0]+1)
    fields = paper_fields(u)
    report = {}
    for field in ("c", "eta_alpha", "eta_beta", "phi"):
        raw = reference("fig3a_"+field)
        report[field] = compare(OUT/f"fig3a_{field}_comparison.csv", u, fields[field],
                                raw["u"], raw[field])
    a, b = reference("fig3a_eta_alpha"), reference("fig3a_eta_beta")
    x = np.union1d(a["u"], b["u"])
    x = x[x <= min(a["u"][-1], b["u"][-1])]
    report["fig3a_alpha_beta_equality"] = markers(x, sample(a["u"], a["eta_alpha"], x)
                                                - sample(b["u"], b["eta_beta"], x), 0)
    report["calculated_alpha_beta_equality"] = markers(u, fields["eta_alpha"]-fields["eta_beta"], 0)
    return report


def main():
    report = dict(frozen={}, initial_W_Zr=weight_fraction(C0),
                  nominal_10wt_Zr_atom_fraction=(.1/M_ZR)/(.1/M_ZR+.9/M_U))
    for case in CASES:
        report["frozen"][case] = {name: frozen(case, name, b)
                                   for name, b in [("fresh", 0.), ("end", B_END)]}
    report["fixed_state"] = fixed_state()
    report["paper_initial"] = check_initial()
    write_json(OUT/"verification.json", report)
    print("Frozen profiles and initial states checked. Fig. 5 center:", report["fixed_state"]["center"])


if __name__ == "__main__":
    main()
