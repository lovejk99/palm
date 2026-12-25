"""Gapped Fig. 4 readings, exact radial differences on linear segments and markers."""
import json

import numpy as np

from heat import C0, REF, RADIUS, digest, read, table

PROFILES = ("c","phi","eta_alpha","eta_beta")


def metadata():
    return json.loads((REF/"fig4_digitization.json").read_text())


def reference(field):
    info = metadata()
    path = REF/f"fig4_{field}.csv"
    if digest(path) != info["paths"][field]["csv_sha256"]:
        raise ValueError(f"Changed source coordinates in {path}")
    rows = read(path)
    if (len(rows) != info["paths"][field]["vertices"]
            or not np.allclose(rows["r_m"],RADIUS*rows["u"],atol=1e-15,rtol=0)
            or np.any((rows["u"]<0)|(rows["u"]>1))):
        raise ValueError(f"Invalid Fig. 4 calibration in {path}")
    return rows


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


def regions(u, c, ut, t, uphi, phi, c0=C0):
    """Use true turning points and the warm side of the alpha/beta boundary.

    For a common geometric width measure, list every connected interval below the
    stated initial inventory in this inner region. Include the surface separately.
    """
    gamma = markers(uphi, phi, .75, descending=True)
    ab = [point for point in markers(ut, t, 935.15)
          if point["u"] <= uphi[-1] and sample(uphi, phi, point["u"]) < 1.]
    end = min(u[-1], ab[0]["u"] if ab else ut[-1])
    # Keep both ends of flat local minima, without treating a final drop as a trough.
    changing = np.flatnonzero(np.diff(c))
    minima = []
    for left, right in zip(changing, changing[1:]):
        if c[left] > c[left+1] and c[right+1] > c[right]:
            minima.append(dict(u_span=[u[left+1], u[right]], c=c[right]))
    inner = [item for item in minima if item["u_span"][1] <= end]
    lowest = min(inner, key=lambda item: item["c"], default=None)
    edges = [p for p in markers(u, c, c0) if 0 < p["u"] < end]
    # Keep both ends when a plateau lies exactly on the depletion level.
    at_level = u[(c == c0) & (u < end)]
    breaks = np.unique([0., *(item["u"] for item in edges), *at_level, end])
    depleted = []
    for a, b in zip(breaks, breaks[1:]):
        # On any plateau exactly at C0 only the strictly depleted side is counted.
        if b > a and sample(u, c, (a+b)/2) < c0:
            depleted.append([a, b])
    return dict(gamma_075=gamma, central_gamma_u=gamma[0]["u"] if phi[0] >= .75 and gamma else None,
                alpha_beta_equality=ab, inner_end=end, turning_minima=minima,
                interior_minimum=lowest, inner_c0_crossings=edges,
                depleted_intervals=depleted, depleted_width_u=sum((b-a for a, b in depleted), 0.),
                surface_or_last_u=u[-1], surface_or_last_c=c[-1],
                area_coverage=u[-1]**2, inventory_contribution=inventory(u, c),
                covered_mean=inventory(u, c)/u[-1]**2)


def raster_segments(field):
    rows = reference(field)
    return [rows[rows["segment"] == i] for i in np.unique(rows["segment"])]


def compare_raster(path, field, x, y):
    pieces, stats = [], []
    for row in raster_segments(field):
        u = np.union1d(row["u"], x[(x > row["u"][0]) & (x < row["u"][-1])])
        ref = sample(row["u"], row[field], u)
        value = sample(x, y, u)
        pieces.append(np.column_stack((u, u*RADIUS, np.full_like(u, row["segment"][0]),
                                       value, ref, value-ref)))
        stats.append(metrics(u, value-ref))
    u, r, segment, value, source, delta = np.concatenate(pieces).T
    table(path, u=u, r_m=r, segment=segment, PALM=value, source=source, difference=delta)
    length = sum(s["coverage"] for s in stats)
    return dict(segments=stats, coverage=length, signed_min=min(delta), signed_max=max(delta),
                rms=np.sqrt(sum(s["rms"]**2*s["coverage"] for s in stats)/length))


def image_markers():
    """Direct crossings only. A bracket may straddle the hidden red/blue intersection."""
    gamma = [p for part in raster_segments("phi")
             for p in markers(part["u"],part["phi"],.75,descending=True)]
    a,b = reference("eta_alpha"), reference("eta_beta")
    u,i,j = np.intersect1d(a["u"], b["u"], return_indices=True)
    alpha,beta = a["eta_alpha"][i],b["eta_beta"][j]
    delta = alpha-beta
    crossings = np.flatnonzero((delta[1:]*delta[:-1]<0)&
                               (np.minimum(alpha[:-1]+beta[:-1],alpha[1:]+beta[1:])>.01))
    ab = [dict(bracket=[u[l],u[l+1]],alpha_minus_beta=delta[l:l+2].tolist(),
               pixels=a["x_px"][i[l:l+2]].tolist()) for l in crossings]
    # Use the printed zone lines only to separate the inner and surface
    # troughs in this raster. No interpolation through obscured samples.
    zones = metadata()["zone_u"]
    c = reference("c")
    inner = c[(c["u"]>zones[0])&(c["u"]<zones[1])]
    minimum = np.min(inner["c"])
    resolution = 2/(metadata()["axes"]["y_px"][0]-metadata()["axes"]["y_px"][-1])
    bottom = inner[inner["c"]<=minimum+resolution]
    groups = np.split(bottom,np.flatnonzero(np.diff(bottom["x_px"])>1)+1)
    floor = [dict(u_span=[g["u"][0],g["u"][-1]],c_min=min(g["c"]),c_max=max(g["c"]))
             for g in groups]
    visible = raster_segments("c")
    edges = [q for p in visible for q in markers(p["u"],p["c"],C0)]
    area = sum(p["u"][-1]**2-p["u"][0]**2 for p in visible)
    mass = sum(inventory(p["u"],p["c"]) for p in visible)
    return dict(zone_u=zones, gamma_075=gamma, alpha_beta=ab,
                initial_level_crossings=edges, interior_floor=floor,
                first_c=[c["u"][0],c["c"][0]], last_c=[c["u"][-1],c["c"][-1]],
                area_coverage=area,visible_inventory=mass, full_mean_bounds=[mass,mass+1-area])
