"""Read-only source profiles and unweighted piecewise linear radial comparisons."""
import json

import numpy as np

from heat import REF, RADIUS, digest, read, table

PANELS = {"c": "5a", "T_K": "5b", "k_W_m_K": "5c", "phi": "5d"}


def reference(key):
    info = json.loads((REF/f"fig{key[3]}_digitization.json").read_text())
    path = REF/f"{key}.csv"
    meta = info["paths"][key]
    if digest(path) != meta["csv_sha256"]:
        raise ValueError(f"Changed source coordinates: {path}")
    rows = read(path)
    if len(rows) != meta["vertices"] or not np.allclose(rows["r_m"], RADIUS*rows["u"],
                                                       atol=1e-15, rtol=0):
        raise ValueError(f"Bad calibration in {path}")
    return rows


def curve(field):
    """Return only the visible Fig. 5 path, including the intersection with the ceiling."""
    rows = reference(f"fig{PANELS[field]}_zero_porosity")
    u, y = rows["u"], rows[field]
    if not np.all(np.diff(u) > 0) or u[0] != 0 or u[-1] > 1:
        raise ValueError("Invalid normalized radius")
    if field == "k_W_m_K":
        if not np.array_equal(rows["visible"], y <= 50):
            raise ValueError("Inconsistent Fig. 5c clip mask")
        j = int(sum(rows["visible"]))
        if not 0 < j < len(y) or np.any(y[:j] > 50) or np.any(y[j:] <= 50):
            raise ValueError("Expected one upper crossing")
        border = np.interp(50., y[j-1:j+1], u[j-1:j+1])
        return np.r_[u[:j], border], np.r_[y[:j], 50.]
    return u, y


def sample(x, y, u):
    if np.min(u) < x[0] or np.max(u) > x[-1] or not np.all(np.diff(x) > 0):
        raise ValueError("Interpolation would leave a resolved interval")
    return np.interp(u, x, y)


def metrics(u, d):
    if len(d) != len(u) or len(u) < 2 or not np.all(np.diff(u) > 0):
        raise ValueError("Empty or unordered comparison domain")
    a, b = d[:-1], d[1:]
    rms = np.sqrt(np.sum(np.diff(u)*(a*a+a*b+b*b))/(3*(u[-1]-u[0])))
    return dict(u_start=u[0], u_end=u[-1], coverage=u[-1]-u[0],
                rms=rms, max_abs=max(abs(d)), u_max_abs=u[np.argmax(abs(d))],
                signed_min=min(d), signed_max=max(d))


def compare(path, x, y, xs, ys):
    lo, hi = max(x[0], xs[0]), min(x[-1], xs[-1])
    u = np.union1d(x, xs)
    u = u[(u >= lo) & (u <= hi)]
    value = sample(x, y, u)
    ref = sample(xs, ys, u)
    delta = value-ref
    table(path, u=u, r_m=u*RADIUS, PALM=value, source=ref, difference=delta)
    return dict(calculated_center=value[0], source_center=ref[0], center_difference=delta[0],
                **metrics(u, delta))


def inventory(u, c):
    """Integrate 2*u*c for each linear segment on the supplied interval only."""
    return np.sum(np.diff(u)/3*((2*u[:-1]+u[1:])*c[:-1]+(u[:-1]+2*u[1:])*c[1:]))


def markers(u, values, level, descending=False):
    below = values-level
    ids = np.flatnonzero((below[:-1]*below[1:] < 0) | (below[1:] == 0))
    result = []
    for j in ids:
        a, b = below[j:j+2]
        if a == b or (descending and a < b):
            continue
        result.append(dict(u=u[j]+(u[j+1]-u[j])*a/(a-b), bracket=[u[j], u[j+1]]))
    return result


def zr_features(u, c):
    """Keep the interior depletion separate from the rightmost available point."""
    candidates = np.flatnonzero((c[1:-1] <= c[:-2]) & (c[1:-1] <= c[2:])
                                & ((c[1:-1] < c[:-2]) | (c[1:-1] < c[2:])))+1
    interior = None
    if len(candidates):
        j = candidates[c[candidates].argmin()]
        a = b = j
        while a > 0 and c[a-1] == c[j]:
            a -= 1
        while b+1 < len(c) and c[b+1] == c[j]:
            b += 1
        interior = dict(u_span=[u[a], u[b]], value=c[j])
    return dict(interior_minimum=interior,
                turning_minima=[dict(u=u[i], c=c[i]) for i in candidates],
                outermost_u=u[-1], outermost_c=c[-1],
                area_coverage=u[-1]**2-u[0]**2, inventory_contribution=inventory(u, c),
                covered_area_mean=inventory(u, c)/(u[-1]**2-u[0]**2))
