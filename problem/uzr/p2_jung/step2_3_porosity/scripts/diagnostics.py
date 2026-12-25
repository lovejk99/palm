"""Match completed DP-81 histories to their actual profiles and check heat and KKS."""
import json
import re

import numpy as np

from heat import (B_END, C0, MESHES, POWER, ROOT, RADIUS, TIMES, TS, conductivity,
                  digest, directory, porosity, power_density, read, reduction)
from thermodynamics import R, VM, energy, switch


def completed(case, mesh):
    out = directory(case, mesh)
    record = json.loads((out/"execution.json").read_text())
    if not record["completed"] or digest(out/"porous.csv") != record["history_sha256"]:
        raise ValueError("Incomplete run or unmatched history")
    for name, value in record["input_sha256"].items():
        if digest(ROOT/name) != value:
            raise ValueError(f"Input changed since run: {name}")
    history = read(out/"porous.csv")
    times = history["time"]
    schedule = TIMES
    if abs(history["center_c"][0] - C0) > 1e-12:
        raise ValueError("Wrong initial composition")
    if times[0] != 0 or times[-1] != schedule[-1] or np.any(np.diff(times) <= 0):
        raise ValueError("Unordered or incomplete time history")
    if not np.allclose(history["burnup"], B_END*times/schedule[-1], rtol=0, atol=1e-12):
        raise ValueError("Inconsistent burnup schedule")
    steps = np.diff(times)
    _, dt, cap = MESHES[mesh]
    if steps[0] != dt or np.max(steps) > cap+1e-6:
        raise ValueError("Unexpected time controls")
    saved = {}
    for time in schedule:
        index, = np.flatnonzero(times == time)
        saved[int(index)] = time
    name = f"porous_profile_{len(history)-1:04d}.csv"
    if name != record["final_name"] or digest(out/name) != record["final_sha256"]:
        raise ValueError("Unmatched final profile")
    log = (out/"porous.log").read_text()
    attempts = re.findall(r"^Time Step (\d+),", log, flags=re.M)
    retries = len([i for i in attempts if int(i) > 0])-len(steps)
    if retries < 0 or "Aborting as solve did not converge" in log:
        raise ValueError("Solver log and accepted times disagree")
    return history, saved, dict(accepted_steps=len(steps), cutbacks=retries,
        dt_min_s=steps.min(), dt_max_s=steps.max(), end_time_s=times[-1])


def snapshot(case, mesh, index, row):
    path = directory(case, mesh)/f"porous_profile_{index:04d}.csv"
    a = np.loadtxt(path, delimiter=",", skiprows=1)
    with path.open() as stream:
        names = stream.readline().strip().split(",")
    if (a.shape != (MESHES[mesh][0]+1, len(names)) or not np.all(np.isfinite(a))):
        raise ValueError(f"Incomplete/nonfinite fields in {path}")
    data = {key: a[:, i] for i, key in enumerate(names)}
    if not np.allclose(data["x"], np.linspace(0, RADIUS, len(a)), atol=1e-15, rtol=0):
        raise ValueError(f"Mesh mismatch in {path}")
    for field, key in (("T", "center_T"), ("c", "center_c")):
        if not np.isclose(data[field][0], row[key], rtol=1e-12, atol=1e-12):
            raise ValueError(f"Profile/time mismatch in {path}")
    for key in ("c_alpha_beta", "c_gamma"):
        if not np.all((data[key] > 0) & (data[key] < 1)):
            raise ValueError(f"Invalid log argument in {path}")
    if abs(data["T"][-1]-TS) > 1e-8:
        raise ValueError(f"Surface temperature mismatch in {path}")
    data["P"] = porosity(case, data["phi"], row["burnup"])
    data["k0"] = conductivity(data["c"], data["T"])
    data["k"] = data["k0"]*reduction(data["P"])
    return data


def heat_balance(data, b, case):
    """Assemble the finite element heat residual with the same two Gauss points."""
    x, t, c = data["x"], data["T"], data["c"]
    u, du = x/RADIUS, np.diff(x)/RADIUS
    residual = np.zeros_like(u)
    means = np.zeros(4)
    for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
        l, r = (1-xi)/2, (1+xi)/2
        v = l*u[:-1]+r*u[1:]
        k0 = conductivity(l*c[:-1]+r*c[1:], l*t[:-1]+r*t[1:])
        p = porosity(case, l*data["phi"][:-1]+r*data["phi"][1:], b)
        ratio = reduction(p)
        k = k0*ratio
        means += np.stack((p, k0, k, ratio)) @ (du*v)
        flow = np.pi*v*k*np.diff(t)/du
        source = np.pi*RADIUS**2*power_density(b)*du*v
        residual[:-1] -= flow+l*source
        residual[1:] += flow-r*source
    return dict(mean_porosity=means[0], mean_k0=means[1], mean_k=means[2],
                mean_reduction=means[3], heat_reaction_W_m=-residual[-1],
                reaction_minus_power_W_m=-residual[-1]-POWER*(1-b),
                free_heat_residual_W_m=max(abs(residual[:-1])))


def kks_checks(data):
    """Reassemble weak KKS constraints, using two-point quadrature and 2*pi*r."""
    x = data['x']
    dx = np.diff(x)
    residuals = np.zeros((3, len(x)))
    volume = np.zeros(len(x))
    mass = 0.0
    for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
        left, right = (1-xi)/2, (1+xi)/2
        values = {key: left*data[key][:-1]+right*data[key][1:]
                  for key in ['c','phi','c_alpha_beta','c_gamma','w','T']}
        r = left*x[:-1]+right*x[1:]
        weight = dx/2*2*np.pi*r
        h = switch(values['phi'])
        fa = energy('alpha_beta',values['c_alpha_beta'],values['T'])
        fg = energy('gamma',values['c_gamma'],values['T'])
        errors = np.array([(1-h)*values['c_alpha_beta']+h*values['c_gamma']-values['c'],
                           fa[1]-fg[1], fa[1]-values['w']])
        residuals[:,:-1] += errors*left*weight
        residuals[:,1:] += errors*right*weight
        volume[:-1] += left*weight
        volume[1:] += right*weight
        mass += np.dot(weight, values['c'])
    residuals /= volume
    residuals[1:] /= R*data['T']/VM
    maxima = np.max(np.abs(residuals), axis=1)
    h = switch(data['phi'])
    nodal_balance = (1-h)*data['c_alpha_beta']+h*data['c_gamma']-data['c']
    nodal_pot = (energy('alpha_beta',data['c_alpha_beta'],data['T'])[1]
                 -energy('gamma',data['c_gamma'],data['T'])[1])*VM
    return dict(weak_partition_residual=float(maxima[0]),
                weak_equal_potential_residual=float(maxima[1]),
                weak_potential_definition_residual=float(maxima[2]),
                nodal_partition_discrepancy=float(np.max(np.abs(nodal_balance))),
                nodal_potential_discrepancy_J_mol=float(np.max(np.abs(nodal_pot))),
                reconstructed_RZ_mass=float(mass))
