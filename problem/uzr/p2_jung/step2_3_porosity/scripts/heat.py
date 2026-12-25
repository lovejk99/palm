"""DP-81 material laws, run locations and independent fresh heat calculation."""
from pathlib import Path
import hashlib
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT, REF = ROOT/'results', ROOT/'reference'
RADIUS, TS, C0 = .00217, 900., .23
POWER, B_END, END_TIME = 24000., .036, 24537600.
M_U, M_ZR = 238.02891, 91.224
CASES = {"phase": None, "dense": 0., "p10": .10, "p20": .20, "p30": .30}
CONSTANTS = tuple(key for key, p in CASES.items() if p is not None)
MESHES = {"main": (1000, 10., 100000.), "refinement": (2000, 5., 50000.)}
TIMES = (0., 6816000., 10224000., END_TIME)
DENSE_STEP = ROOT.parent/"step2_2_k0"


def directory(case, mesh="main"):
    if case not in CASES or mesh not in MESHES:
        raise ValueError((case, mesh))
    base = OUT if mesh == "main" else OUT/mesh
    return base if case == "phase" else base/case


def porosity(case, phi, b):
    """Keep the unmodified phase field, including any excursions outside [0, 1]."""
    phi, b = np.broadcast_arrays(np.asarray(phi, float), np.asarray(b, float))
    if np.any(b < 0):
        raise ValueError("Negative burnup")
    if CASES[case] is None:
        return np.minimum(b/.010, 1.)*(.13+.27*phi)
    return np.full_like(phi, CASES[case])


def reduction(p):
    p = np.asarray(p)
    if not np.all(np.isfinite(p) & (p < 1)):
        raise ValueError("Nonfinite porosity or nonpositive solid fraction")
    return (1-p)**1.5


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


def homogeneous_profile(r, p=0., b=0., c=C0):
    """Invert the integrated conductivity for a spatially uniform composition."""
    target = power_density(b)*(RADIUS**2-np.asarray(r)**2)/(4*reduction(p))
    lo, hi = np.full_like(target, TS), np.full_like(target, TS+250)
    if np.any(target < -1e-9) or np.any(primitive(hi, c) < target):
        raise ValueError("Outside the uniform heat solution bracket")
    for _ in range(54):
        mid = (lo+hi)/2
        lower = primitive(mid, c) < target
        lo, hi = np.where(lower, mid, lo), np.where(lower, hi, mid)
    return (lo+hi)/2


if __name__ == "__main__":
    for case in CASES:
        p = porosity(case, .5, 0.)
        print(f"{case}   fresh center {homogeneous_profile(0., p):.8f} K")
