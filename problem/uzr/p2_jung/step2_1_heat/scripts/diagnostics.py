"""Steady-solve integrity checks and independent radial heat calculations."""
import json

import numpy as np

from heat import (ROOT, RADIUS, POWER, SURFACE, check_profile, conductivity, digest,
                  folder, read)


def completed(case, nx):
    """Read one complete, matched solve. The steady final output index is one."""
    directory = folder(case, nx)
    record = json.loads((directory / "execution.json").read_text())
    if not record["completed"] or digest(ROOT / "step2_1.i") != record["input_sha256"]:
        raise ValueError(f"Incomplete solve or changed input at {directory}")
    for filename in ("case.json", "conductivity.csv", "heat.csv", "heat_profile_0001.csv"):
        if digest(directory / filename) != record["files"][filename]:
            raise ValueError(f"Unmatched solver data: {directory / filename}")
    spec = json.loads((directory / "case.json").read_text())
    if (spec["case"], spec["nx"]) != (case, nx):
        raise ValueError("Case and mesh do not match output directory")
    r, k = conductivity(case)
    table = read(directory / "conductivity.csv")
    if not np.array_equal(table["r_m"], r) or not np.array_equal(table["k_W_m_K"], k):
        raise ValueError("Conductivity input changed. Re-run the solver.")
    history = read(directory / "heat.csv")
    profile = read(directory / "heat_profile_0001.csv")
    u, t = profile["x"] / RADIUS, profile["T"]
    check_profile(u, t)
    if (history["time"][-1] != 1 or len(u) != nx+1
            or not np.allclose(u, np.linspace(0, 1, nx+1), rtol=0, atol=1e-12)
            or not np.isclose(history["center_T"][-1], t[0], rtol=0, atol=1e-8)
            or not np.isclose(t[-1], SURFACE, rtol=0, atol=1e-8)):
        raise ValueError(f"Invalid steady output at {directory}")
    u[0], u[-1] = 0., 1.
    return u, t, r/RADIUS, k, history[-1]


def heat_drop(x, k, u):
    """Integrate from each u to u[-1], splitting at all conductivity vertices."""
    check_profile(x, k)
    if not np.isfinite(u).all() or np.any(np.diff(u) <= 0) or u[0] < x[0] or u[-1] > x[-1]:
        raise ValueError("Invalid integration interval or missing conductivity")
    cuts = np.union1d(u, x[(x > u[0]) & (x < u[-1])])
    z, w = np.polynomial.legendre.leggauss(8)
    half = np.diff(cuts) / 2
    v = cuts[:-1, None] + half[:, None] * (1 + z)
    segment = half * ((v / np.interp(v, x, k)) @ w) * POWER/(2*np.pi)
    return np.r_[np.cumsum(segment[::-1])[::-1], 0.][np.searchsorted(cuts, u)]


def uniform_grid(x, k):
    """Plan's 10001-point quadrature on a complete model input."""
    if x[0] != 0 or x[-1] != 1:
        raise ValueError("Full-radius quadrature requires both endpoints")
    u = np.linspace(0, 1, 10001)
    values = np.interp(u, x, k)
    f = POWER/(2*np.pi) * u/values
    area = np.diff(u) * (f[1:] + f[:-1]) / 2
    return u, values, SURFACE + np.r_[np.cumsum(area[::-1])[::-1], 0.]


def radial_rms(u, delta):
    """Exact unweighted radial RMS of a linear interpolant on its union of knots."""
    if len(u) < 2 or np.any(np.diff(u) <= 0):
        raise ValueError("Empty or unordered common domain")
    a, b = delta[:-1], delta[1:]
    return float(np.sqrt(np.sum(np.diff(u)*(a*a + a*b + b*b)) / (3*(u[-1]-u[0]))))


def heat_balance(u, t, x, k, row):
    """Reassemble FE loads with the input's seventh-order (4-point) Gauss rule."""
    z, w = np.polynomial.legendre.leggauss(4)
    s = (1 + z)/2
    du = np.diff(u)
    v = u[:-1, None] + du[:, None]*s
    measure = du[:, None]*w/2
    gradient = np.diff(t) / du
    # Weak residual at left/right nodes of each linear element, in W/m.
    conduction = 2*np.pi*gradient/du * np.sum(measure*v*np.interp(v, x, k), axis=1)
    load = 2*POWER*measure*v
    residual = np.zeros_like(t)
    residual[:-1] -= conduction + load @ (1-s)
    residual[1:] += conduction - load @ s
    # Direct gradient is one sided. The reaction also includes the end-node load.
    surface = -2*np.pi*k[-1]*gradient[-1]
    return dict(line_power_W_m=POWER, source_W_m=row["linear_power"],
                source_minus_power_W_m=row["linear_power"]-POWER,
                outward_W_m=row["outward_power"], outward_minus_power_W_m=row["outward_power"]-POWER,
                reconstructed_outward_W_m=surface, weak_surface_reaction_W_m=-residual[-1],
                reaction_minus_power_W_m=-residual[-1]-POWER,
                free_node_max_residual_W_m=float(np.max(abs(residual[:-1]))))


def visible_curves(k_data, t_data):
    """Keep the visible prefix only, with its exact intersection with the top frame."""
    u, values = k_data["u"], k_data["k_W_m_K"]
    inside = k_data["visible"] == 1
    if not np.array_equal(inside, values <= 50) or not inside[0] or np.any(np.diff(inside.astype(int)) > 0):
        raise ValueError("Invalid conductivity clipping mask")
    if not inside.all():
        j = int(inside.sum())
        crossing = np.interp(50., values[j-1:j+1], u[j-1:j+1])
        u, values = np.r_[u[:j], crossing], np.r_[values[:j], 50.]
    a, b = t_data["u"], t_data["T_K"]
    end = min(u[-1], a[-1])
    stations = np.unique(np.r_[np.linspace(0, end, 10001), a[a < end], u[u < end]])
    drop = heat_drop(u, values, stations)
    paper = np.interp(stations, a, b)
    return stations, drop, paper - paper[-1]
