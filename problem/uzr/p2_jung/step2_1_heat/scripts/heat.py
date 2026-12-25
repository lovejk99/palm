"""DP-81 heat inputs, table readers and solver preparation. No temperature fitting."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "reference"
OUT = ROOT / "results"
RADIUS = 0.00217        # m
SURFACE = 900.0         # K
LHGR = 24000.0          # W/m before reduction
BURNUP = 0.036
POWER = LHGR * (1 - BURNUP)
QDOT = POWER / (np.pi * RADIUS**2)
CONSTANT_K = 25.0       # W/(m K), the Step 1.7 constant-k check
PUBLISHED = ("baseline", "zero_porosity")
CASES = (*PUBLISHED, "constant")
MESHES = (1000, 2000)


def folder(case, nx):
    if case not in CASES or nx not in MESHES:
        raise ValueError((case, nx))
    base = OUT if nx == MESHES[0] else OUT / "refinement"
    return base if case == "baseline" else base / case


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def read(path):
    data = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
    if not data.size or not all(np.isfinite(data[k]).all() for k in data.dtype.names):
        raise ValueError(f"Empty or nonfinite data in {path}")
    return data


def check_profile(x, values):
    if (len(x) < 2 or len(values) != len(x) or not np.isfinite(x).all()
            or not np.isfinite(values).all() or np.any(np.diff(x) <= 0)
            or np.any(values <= 0)):
        raise ValueError("Need ordered coordinates and finite positive profile values")


def source(case, panel):
    """Original calibrated vertices. No inserted surface values."""
    if case not in PUBLISHED or panel not in ("b", "c"):
        raise ValueError((case, panel))
    path = REF / f"fig5{panel}_{case}.csv"
    info = json.loads((REF / "fig5_digitization.json").read_text())["paths"][path.stem]
    if digest(path) != info["csv_sha256"]:
        raise ValueError(f"Reference changed since extraction: {path}")
    rows = read(path)
    y = rows["T_K" if panel == "b" else "k_W_m_K"]
    check_profile(rows["u"], y)
    if rows["u"][0] != 0 or rows["u"][-1] > 1:
        raise ValueError(f"Invalid radius range in {path}")
    return rows


def conductivity(case):
    """Return coordinates in m and prescribed k in W/(m K) for the full solve."""
    if case == "constant":
        return np.array([0.0, RADIUS]), np.full(2, CONSTANT_K)
    raw = source(case, "c")
    radius = raw["r_m"].copy()
    k = raw["k_W_m_K"]
    check_profile(radius, k)
    if not np.allclose(radius, RADIUS * raw["u"], rtol=0, atol=1e-15):
        raise ValueError("Inconsistent conversion of normalized radius")
    if not 0.998 < raw["u"][-1] <= 1:
        raise ValueError("Incomplete conductivity path. Check the unclipped PDF vertices.")
    # In this PDF the final vertex lies one element short of the u=1 tick.
    # Only the full-domain model places it at R. Do not change any reference data.
    radius[-1] = RADIUS
    return radius, k


def prepare(case, nx):
    directory = folder(case, nx)
    directory.mkdir(parents=True, exist_ok=True)
    radius, k = conductivity(case)
    np.savetxt(directory / "conductivity.csv", np.column_stack((radius, k)),
               delimiter=",", header="r_m,k_W_m_K", comments="", fmt="%.17g")
    write_json(directory / "case.json", dict(
        case=case, nx=nx, radius_m=RADIUS, surface_K=SURFACE,
        initial_power_W_m=LHGR, burnup=BURNUP, linear_power_W_m=POWER, qdot_W_m3=QDOT,
        conductivity_source=(f"Fig. 5c {case}, last knot assigned to R in solver input only"
                             if case in PUBLISHED else f"constant {CONSTANT_K} W/(m K)")))
    return directory


if __name__ == "__main__":
    for name in CASES:
        for elements in MESHES:
            print(prepare(name, elements) / "conductivity.csv")
