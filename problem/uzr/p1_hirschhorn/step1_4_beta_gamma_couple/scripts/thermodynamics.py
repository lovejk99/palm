"""Step 1.4 thermodynamics and KKS initialization; SI energy densities.

Reuse the verified Step 1.1 expressions without changing that step. Only the
beta interaction parameter and molar volume differ, as in Hirschhorn 2020.
"""

import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent / "step1_1_thermo"))
from free_energies import evaluate

# Use the same HIT input as PALM for the initial profiles and phase partition.
moose_dir = Path(os.environ.get("MOOSE_DIR") or ROOT.parents[4] / "moose")
sys.path.insert(0, str(moose_dir / "python"))
import pyhit

INPUT = pyhit.load(str(ROOT / "step1_4.i"))
MESH = next(block for block in INPUT.children if block.name == "Mesh")
TEMPERATURE = float(INPUT["T_value"])
VM = float(INPUT["Vm_value"])
BETA_INTERACTION = float(INPUT["Lbeta_value"])
C_LEFT = float(INPUT["c_left"])
C_RIGHT = float(INPUT["c_right"])
WIDTH = float(INPUT["interface_width"])
SHAPE = float(INPUT["interface_shape"])
CENTER = float(INPUT["interface_center"])


def energy(phase, c, interaction=BETA_INTERACTION):
    values = evaluate("original_"+phase, c, TEMPERATURE, vm=VM)
    if phase == "beta":
        c = np.asarray(c)
        values += (interaction-27000)/VM*np.array([c*(1-c), 1-2*c, -2+0*c])
    return values


def switch(phi):
    return phi**3*(6*phi**2-15*phi+10)


def tie_line(interaction=BETA_INTERACTION):
    concentrations = np.array([0.02, 0.04])
    for _ in range(60):
        cb, cg = concentrations
        fb, fg = energy("beta", cb, interaction), energy("gamma", cg)
        residual = np.array([fb[1]-fg[1], fb[0]-cb*fb[1]-fg[0]+cg*fg[1]])
        if np.max(np.abs(residual))*VM < 1e-7:
            return concentrations
        jacobian = np.array([[fb[2], -fg[2]], [-cb*fb[2], cg*fg[2]]])
        update = np.linalg.solve(jacobian, residual)
        damping = 1.0
        while np.any(concentrations-damping*update <= 0):
            damping *= 0.5
        concentrations -= damping*update
    raise RuntimeError("Common tangent did not converge")


def partition(c, phi):
    """Find initial phase concentrations using equal chemical potentials.

    Both free energies are convex on the concentration intervals used here.
    Vectorized Newton steps solve the two local KKS constraints at mesh nodes.
    """
    h = switch(phi)
    cb = np.maximum(c*0.55, 1e-12)
    cg = np.maximum(c, 1e-12)
    for _ in range(100):
        fb, fg = energy("beta", cb), energy("gamma", cg)
        balance = (1-h)*cb+h*cg-c
        potential = fb[1]-fg[1]
        determinant = -(1-h)*fg[2]-h*fb[2]
        db = (-fg[2]*balance-h*potential)/determinant
        dg = ((1-h)*potential-fb[2]*balance)/determinant
        damping = np.ones_like(c)
        for value, update in ((cb, db), (cg, dg)):
            damping = np.minimum(damping, np.where(update > 0,
                0.8*value/np.maximum(update, 1e-300), 1.0))
            damping = np.minimum(damping, np.where(update < 0,
                0.8*(0.25-value)/np.maximum(-update, 1e-300), 1.0))
        cb -= damping*db
        cg -= damping*dg
        if np.max(np.abs(balance)) < 1e-13 and np.max(np.abs(potential))*VM < 1e-7:
            return cb, cg, energy("beta", cb)[1]
    raise RuntimeError("Initial KKS partition did not converge")


def prepare(nx=None):
    import json
    (ROOT / "results").mkdir(exist_ok=True)
    if nx is None:
        nx = int(MESH["nx"])
    x = np.linspace(float(MESH["xmin"]), float(MESH["xmax"]), nx+1)
    phi = 0.5*(1+np.tanh((x-CENTER)/(WIDTH/SHAPE)))
    c = C_LEFT+(C_RIGHT-C_LEFT)*phi
    cb, cg, w = partition(c, phi)
    np.savetxt(ROOT / "results/initial_conditions.csv",
               np.column_stack((x, c, phi, cb, cg, w)), delimiter=",",
               header="x,c,phi,c_beta,c_gamma,w", comments="")
    modified = tie_line()
    original = tie_line(27000.0)
    report = dict(T_K=TEMPERATURE, Vm_m3_mol=VM,
                  beta_interaction_J_mol=BETA_INTERACTION,
                  modified_tie_line=modified.tolist(), original_tie_line=original.tolist(),
                  paper_approximate_tie_line=[0.02, 0.04],
                  tie_line_absolute_errors=np.abs(modified-[0.02, 0.04]).tolist(), initial_pure_U_approximation=C_LEFT,
                  initial_mass_balance_error=float(np.max(np.abs((1-switch(phi))*cb+switch(phi)*cg-c))),
                  initial_chemical_potential_error_J_mol=float(np.max(np.abs(energy("beta",cb)[1]-energy("gamma",cg)[1]))*VM))
    (ROOT / "results/thermodynamic_check.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2), flush=True)
    return report


if __name__ == "__main__":
    prepare()
