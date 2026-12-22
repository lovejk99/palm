"""Step 1.4 thermodynamics and KKS initialization; SI energy densities.

Reuse the verified Step 1.1 expressions without changing that step. Only the
beta interaction parameter and molar volume differ, as in Hirschhorn 2020.
"""

from functools import partial
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(1, str(ROOT.parent / "step1_1_thermo/scripts"))
from free_energies import evaluate

def energy(phase, c, *, temperature, vm, interaction):
    values = evaluate("original_"+phase, c, temperature, vm=vm)
    if phase == "beta":
        c = np.asarray(c)
        values += (interaction-27000)/vm*np.array([c*(1-c), 1-2*c, -2+0*c])
    return values


def switch(phi):
    return phi**3*(6*phi**2-15*phi+10)


def tie_line(evaluate_energy, vm):
    concentrations = np.array([0.02, 0.04])
    for _ in range(60):
        cb, cg = concentrations
        fb, fg = evaluate_energy("beta", cb), evaluate_energy("gamma", cg)
        residual = np.array([fb[1]-fg[1], fb[0]-cb*fb[1]-fg[0]+cg*fg[1]])
        if np.max(np.abs(residual))*vm < 1e-7:
            return concentrations
        jacobian = np.array([[fb[2], -fg[2]], [-cb*fb[2], cg*fg[2]]])
        update = np.linalg.solve(jacobian, residual)
        damping = 1.0
        while np.any(concentrations-damping*update <= 0):
            damping *= 0.5
        concentrations -= damping*update
    raise RuntimeError("Common tangent did not converge")


def partition(c, phi, evaluate_energy, vm):
    """Find initial phase concentrations using equal chemical potentials.

    Both free energies are convex on the concentration intervals used here.
    Vectorized Newton steps solve the two local KKS constraints at mesh nodes.
    """
    h = switch(phi)
    cb = np.maximum(c*0.55, 1e-12)
    cg = np.maximum(c, 1e-12)
    for _ in range(100):
        fb, fg = evaluate_energy("beta", cb), evaluate_energy("gamma", cg)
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
        if np.max(np.abs(balance)) < 1e-13 and np.max(np.abs(potential))*vm < 1e-7:
            return cb, cg, evaluate_energy("beta", cb)[1]
    raise RuntimeError("Initial KKS partition did not converge")


def prepare(nx=None):
    # Read the same HIT input as the solver when preparing the initial state.
    moose_dir = Path(os.environ.get("MOOSE_DIR") or ROOT.parents[4] / "moose")
    sys.path.insert(0, str(moose_dir / "python"))
    import pyhit

    inputs = pyhit.load(str(ROOT / "step1_4.i"))
    mesh = next(block for block in inputs.children if block.name == "Mesh")
    temperature, vm, interaction = (float(inputs[key]) for key in
                                    ("T_value", "Vm_value", "Lbeta_value"))
    c_left, c_right = float(inputs["c_left"]), float(inputs["c_right"])
    width, shape, center = (float(inputs[key]) for key in
                            ("interface_width", "interface_shape", "interface_center"))
    evaluate_energy = partial(energy, temperature=temperature, vm=vm, interaction=interaction)
    (ROOT / "results").mkdir(exist_ok=True)
    if nx is None:
        nx = int(mesh["nx"])
    x = np.linspace(float(mesh["xmin"]), float(mesh["xmax"]), nx+1)
    phi = 0.5*(1+np.tanh((x-center)/(width/shape)))
    c = c_left+(c_right-c_left)*phi
    cb, cg, w = partition(c, phi, evaluate_energy, vm)
    np.savetxt(ROOT / "results/initial_conditions.csv",
               np.column_stack((x, c, phi, cb, cg, w)), delimiter=",",
               header="x,c,phi,c_beta,c_gamma,w", comments="")
    modified = tie_line(evaluate_energy, vm)
    original = tie_line(partial(evaluate_energy, interaction=27000.0), vm)
    report = dict(T_K=temperature, Vm_m3_mol=vm,
                  beta_interaction_J_mol=interaction,
                  modified_tie_line=modified.tolist(), original_tie_line=original.tolist(),
                  paper_approximate_tie_line=[0.02, 0.04],
                  tie_line_absolute_errors=np.abs(modified-[0.02, 0.04]).tolist(), initial_pure_U_approximation=c_left,
                  initial_mass_balance_error=float(np.max(np.abs((1-switch(phi))*cb+switch(phi)*cg-c))),
                  initial_chemical_potential_error_J_mol=float(np.max(np.abs(evaluate_energy("beta", cb)[1]-evaluate_energy("gamma", cg)[1]))*vm))
    (ROOT / "results/thermodynamic_check.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2), flush=True)
    return report


if __name__ == "__main__":
    prepare()
