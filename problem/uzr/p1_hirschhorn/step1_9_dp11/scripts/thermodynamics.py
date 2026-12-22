"""Simplified Hirschhorn free energies, common tangents and KKS initialization.

Vectorized analytic evaluation of the checked Step 1.1 expressions. All returned
energies and derivatives are densities in J/m^3. Temperature is in kelvin.
"""
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
R = 8.31446261815324
VM = 1.249e-5
TREF = 1010.0
RADIUS = .002170
C0 = .22
END_TIME = 50383872.0


def switch(phi):
    return phi**3*(6*phi**2-15*phi+10)


def inverse_switch(h):
    h = np.asarray(h)
    lo, hi = np.zeros_like(h), np.ones_like(h)
    for _ in range(55):
        mid = (lo+hi)/2
        below = switch(mid) < h
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    return np.where(h <= 0, 0, np.where(h >= 1, 1, (lo+hi)/2))


def alpha_beta_switch(t):
    return .5*(1+np.tanh((t-935.15)/2))


def energy(phase, c, t):
    c, t = np.broadcast_arrays(np.asarray(c, float), np.asarray(t, float))
    if np.any((c <= 0) | (c >= 1)):
        raise ValueError('Require 0 < c < 1 for ideal mixing logarithms')
    if np.any((t < 900) | (t > 1100)):
        raise ValueError('Step 1.9 energy reporting supports 900 <= T <= 1100 K')
    if phase == 'alpha_beta':
        gu = np.where(t < 955,
            -8407.734+130.955151*t-26.9182*t*np.log(t)+1.25156e-3*t*t
            -4.42605e-6*t**3+38568/t,
            -22521.8+292.121093*t-48.66*t*np.log(t))
        gz = -7827.595+125.64905*t-24.1618*t*np.log(t)-4.37791e-3*t*t+34971/t+38000
        mix_t = t
        q, dq, ddq = -7000.0, 0.0, 0.0
        shift = 24*t-23500
    elif phase == 'gamma':
        gu = np.where(t < 1049,
            -752.767+131.5381*t-27.5152*t*np.log(t)-8.35595e-3*t*t+9.67907e-7*t**3+204611/t,
            -4698.365+202.685635*t-38.2836*t*np.log(t))
        gz = (-525.539+124.9457*t-25.607406*t*np.log(t)-3.40084e-4*t*t
              -9.729e-9*t**3+25233/t-7.6143e-11*t**4)
        mix_t = TREF
        x = 1-2*c
        q = 28369.0639-14.741714*TREF+4992.02639*x+2609.10711*x*x
        dq, ddq = -2*4992.02639-4*2609.10711*x, 8*2609.10711
        shift = 0.0
    else:
        raise ValueError(phase)
    f = (1-c)*gu+c*gz+R*mix_t*((1-c)*np.log1p(-c)+c*np.log(c))+c*(1-c)*q+shift
    df = gz-gu+R*mix_t*(np.log(c)-np.log1p(-c))+(1-2*c)*q+c*(1-c)*dq
    ddf = R*mix_t/(c*(1-c))-2*q+2*(1-2*c)*dq+c*(1-c)*ddq
    return np.array([f, df, ddf])/VM


def tie_line(t):
    """Common tangent of the convex simplified energies, including metastable ends."""
    t = np.asarray(t, float)
    ca, cg = np.full_like(t, .01), np.full_like(t, .4)
    for _ in range(100):
        fa, fg = energy('alpha_beta', ca, t), energy('gamma', cg, t)
        r1, r2 = fa[1]-fg[1], fa[0]-ca*fa[1]-fg[0]+cg*fg[1]
        if max(np.max(np.abs(r1)), np.max(np.abs(r2)))*VM < 1e-7:
            return ca, cg
        da = (cg*r1+r2)/((cg-ca)*fa[2])
        dg = (ca*r1+r2)/((cg-ca)*fg[2])
        damping = np.ones_like(t)
        for value, update in ((ca, da), (cg, dg)):
            damping = np.minimum(damping, np.where(update > 0, .8*value/np.maximum(update, 1e-300), 1))
            damping = np.minimum(damping, np.where(update < 0, .8*(1-value)/np.maximum(-update, 1e-300), 1))
        ca -= damping*da
        cg -= damping*dg
    raise RuntimeError('Common tangent failed')


def equilibrium(c, t):
    ca, cg = tie_line(t)
    h = np.clip((c-ca)/(cg-ca), 0, 1)
    return ca, cg, h, inverse_switch(h)


def partition(c, phi, t):
    """Equal diffusion potentials plus mass balance, including single-phase nodes."""
    c, phi, t = np.broadcast_arrays(c, phi, t)
    h = switch(phi)
    ca, cg = tie_line(t)
    for _ in range(100):
        fa, fg = energy('alpha_beta', ca, t), energy('gamma', cg, t)
        bal, pot = (1-h)*ca+h*cg-c, fa[1]-fg[1]
        if np.max(np.abs(bal)) < 1e-13 and np.max(np.abs(pot))*VM < 1e-7:
            return ca, cg, fa[1]
        det = -(1-h)*fg[2]-h*fa[2]
        da, dg = (-fg[2]*bal-h*pot)/det, ((1-h)*pot-fa[2]*bal)/det
        damping = np.ones_like(t)
        for value, update in ((ca, da), (cg, dg)):
            damping = np.minimum(damping, np.where(update > 0, .8*value/np.maximum(update, 1e-300), 1))
            damping = np.minimum(damping, np.where(update < 0, .8*(1-value)/np.maximum(-update, 1e-300), 1))
        ca -= damping*da
        cg -= damping*dg
    raise RuntimeError('KKS partition failed')


def prepare(nx=1000, output='results', pin='dp11'):
    directory = ROOT / output
    directory.mkdir(parents=True, exist_ok=True)
    from heat import homogeneous_profile
    from config import PINS
    x = np.linspace(0, RADIUS, nx+1)
    t = homogeneous_profile(x,pin=pin)
    c = np.full_like(x, C0)
    ca_eq, cg_eq, h_eq, phi = equilibrium(c, t)
    ca, cg, mu = partition(c, phi, t)
    np.savetxt(directory / 'initial_conditions.csv', np.column_stack((x,c,phi,ca,cg,mu,t)),
               delimiter=',', header='r_m,c,phi,c_alpha_beta,c_gamma,w,T', comments='')
    np.savetxt(directory / 'initial_equilibrium.csv', np.column_stack((x,t,ca_eq,cg_eq,h_eq,phi)),
               delimiter=',', header='r_m,T_K,ca_tangent,cg_tangent,h_equilibrium,phi_equilibrium', comments='')
    # Independent cross-check against Step 1.1's polynomial-based evaluator.
    sys.path.insert(1, str(ROOT.parent / 'step1_1_thermo/scripts'))
    from free_energies import evaluate
    comparisons = []
    for phase in ['alpha_beta', 'gamma']:
        for temp in [900.15, 955-1e-3, 955+1e-3, 1000, 1015, 1049-1e-3, 1049+1e-3, 1100]:
            direct = energy(phase, .22, temp)
            checked = evaluate('simplified_'+phase, .22, temp)
            comparisons.append(bool(np.allclose(direct, checked, rtol=1e-12, atol=1e-4)))
    report = dict(nx=nx, pin=pin, end_time_s=PINS[pin]["end_time_s"], center_T_K=float(t[0]), surface_T_K=float(t[-1]),
                  c0=C0, initial_phi_min=float(phi.min()), initial_phi_max=float(phi.max()),
                  initial_mass_balance_error=float(np.max(np.abs((1-switch(phi))*ca+switch(phi)*cg-c))),
                  initial_potential_error_J_mol=float(np.max(np.abs(energy('alpha_beta',ca,t)[1]-energy('gamma',cg,t)[1]))*VM),
                  step1_1_energy_checks_passed=all(comparisons))
    (directory / 'initialization.json').write_text(json.dumps(report, indent=2)+'\n')
    if not all(comparisons):
        raise RuntimeError('Mismatch with Step 1.1 free energies')
    print(json.dumps(report, indent=2), flush=True)
    return report


if __name__ == '__main__':
    prepare()
