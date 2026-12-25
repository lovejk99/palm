"""DP-81 conditions, Jung dense conductivity and independent uniform-c solution."""
from pathlib import Path
import hashlib
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT, REF = ROOT/'results', ROOT/'reference'
RADIUS, TS, C0 = .00217, 900., .23
POWER, B_END, END_TIME = 24000., .036, 24537600.
M_U, M_ZR = 238.02891, 91.224
CASES = {"main": (1000, 10., 100000.), "refinement": (2000, 5., 50000.)}
TIMES = (0., 6816000., 10224000., END_TIME)
REVIEW = OUT/"review"
# One change at a time, always at the same final burnup, with the main mesh.
SENSITIVITIES = ("inventory", "half_time", "eq13")
# These uniform states are evaluated in a no-solve input, never in a coupled run.
# The first pair is the red center read from Fig. 5a,b in the supplied PDF.
PROBES = {"published_center": (.3094033471072242, 943.3991835551817),
          "fuel_surface": (C0, TS), "zero_zr": (0., TS)}


def controls(case):
    """Return the spatial and temporal resolution of a registered run."""
    return CASES["main"] if case in SENSITIVITIES else CASES[case]


def initial_c(case):
    return .225 if case == "inventory" else C0


def checkpoints(case):
    return tuple(t/2 for t in TIMES) if case == "half_time" else TIMES


def chemical_divisor(case):
    return 1 if case == "eq13" else 5


def directory(case):
    if case in SENSITIVITIES:
        return REVIEW/case
    if case not in CASES:
        raise ValueError(case)
    return OUT if case == "main" else OUT/case


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False, default=lambda v: v.item())+"\n")


def table(path, **columns):
    data = np.column_stack(list(columns.values()))
    if not np.all(np.isfinite(data)):
        raise ValueError(f"Nonfinite output in {path}")
    np.savetxt(path, data, delimiter=",", comments="", header=",".join(columns), fmt="%.17g")


def read(path):
    a = np.atleast_1d(np.genfromtxt(path, names=True, delimiter=","))
    if not len(a) or not all(np.isfinite(a[key]).all() for key in a.dtype.names):
        raise ValueError(f"Empty or nonfinite table: {path}")
    return a


def weight_fraction(c):
    c = np.asarray(c, dtype=float)
    if not np.all((c >= 0) & (c <= 1)):
        raise ValueError("Total Zr atom fraction outside [0,1]")
    return c*M_ZR/(c*M_ZR+(1-c)*M_U)


def coefficients(c):
    x = weight_fraction(c)
    d = 1+1.61*x
    return 17.5*(1-2.23*x)/d, .0154*(1+.061*x)/d, 9.38e-6


def conductivity(c, t):
    a, b, d = coefficients(c)
    k = a+t*(b+t*d)
    if not np.all(np.isfinite(k) & (k > 0)):
        raise ValueError("Invalid dense conductivity")
    return k


def power_density(b):
    return POWER*(1-b)/(np.pi*RADIUS**2)


def primitive(t, c=C0):
    a, b, d = coefficients(c)
    return a*(t-TS) + b/2*(t**2-TS**2) + d/3*(t**3-TS**3)


def homogeneous_profile(r, b=0., c=C0):
    """Invert the integrated conductivity for a spatially uniform composition."""
    target = power_density(b)*(RADIUS**2-np.asarray(r)**2)/4
    lo, hi = np.full_like(target, TS), np.full_like(target, TS+250)
    if np.any(target < -1e-9) or np.any(primitive(hi, c) < target):
        raise ValueError("Outside the uniform heat solution bracket")
    for _ in range(54):
        mid = (lo+hi)/2
        lower = primitive(mid, c) < target
        lo, hi = np.where(lower, mid, lo), np.where(lower, hi, mid)
    return (lo+hi)/2


if __name__ == "__main__":
    for burnup in (0., B_END):
        print(f"B={burnup:g}, frozen center {homogeneous_profile(0., burnup):.9f} K")
