"""Part 1 free energies and KKS partition at the transferred DP-11 initial phase field."""
import argparse

import numpy as np

from heat import (CASES, C0, MESHES, RADIUS, TS, conductivity, controls, directory, initial_c, times,
                  porosity, read, reduction, table, write_json)

R = 8.31446261815324
VM = 1.249e-5
TREF = 1010.0

def switch(phi):
    return phi**3*(6*phi**2-15*phi+10)


def alpha_beta_switch(t):
    return .5*(1+np.tanh((t-935.15)/2))


def energy(phase, c, t):
    c, t = np.broadcast_arrays(np.asarray(c, float), np.asarray(t, float))
    if np.any((c <= 0) | (c >= 1)):
        raise ValueError('Require 0 < c < 1 for ideal mixing logarithms')
    if np.any((t < 900-1e-9) | (t > 1100)):
        raise ValueError('Step 2.5 energy reporting supports 900 <= T <= 1100 K')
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


def partition(c, phi, t):
    """Equal diffusion potentials plus mass balance, including single-phase nodes."""
    c, phi, t = np.broadcast_arrays(c, phi, np.asarray(t, dtype=float))
    h = switch(phi)
    ca, cg = np.full_like(t, .02), np.full_like(t, .45)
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


def paper_fields(u, c0=C0):
    phi = .5-.1*u
    t = TS+90*(1-u)
    beta = alpha_beta_switch(t)*(1-phi)
    return dict(c=np.full_like(u, c0, dtype=float), T_K=t, phi=phi, eta_alpha=1-phi-beta, eta_beta=beta)


def prepare(case="baseline", mesh="main"):
    """Keep c and phi fixed. Partition only after the B=0 heat solve."""
    out = directory(case, mesh)
    heat = read(out/"heat_checks/fresh_profile_0001.csv")
    x, t = heat["x"], heat["T"]
    nx = controls(case, mesh)[0]
    if len(t) != nx+1 or not np.allclose(x, np.linspace(0, RADIUS, nx+1), atol=1e-15, rtol=0):
        raise ValueError("Fresh thermal solution has the wrong mesh")
    fields = paper_fields(x/RADIUS, initial_c(case))
    c, phi = fields["c"], fields["phi"]
    p = porosity(case, phi, 0.)
    fresh = read(out/"heat_checks/fresh.csv")[-1]
    if (not np.allclose(heat["c"], c, atol=1e-13, rtol=0)
            or not np.allclose(heat["phi"], phi, atol=1e-13, rtol=0)
            or abs(fresh["mean_porosity"]-p[0]) > 1e-12 or abs(t[-1]-TS) > 1e-8):
        raise ValueError("Fresh solution does not match the requested porosity and fields")
    ca, cg, mu = partition(c, phi, t)
    table(out/"paper_initial.csv", u=x/RADIUS, r_m=x, **fields)
    table(out/"initial_conditions.csv", r_m=x, c=c, phi=phi, c_alpha_beta=ca,
          c_gamma=cg, w=mu, T=t)
    write_json(out/"initialization.json", dict(nx=nx, end_time_s=times(case)[-1], c0=initial_c(case),
        case=case, mesh=mesh, fresh_porosity=p[0],
        guess_center_T_K=fields["T_K"][0], heat_center_T_K=t[0], surface_T_K=t[-1],
        phi_min=phi.min(), phi_max=phi.max(), k_center_W_m_K=conductivity(c[0], t[0])*reduction(p[0]),
        partition_max=np.max(abs((1-switch(phi))*ca+switch(phi)*cg-c)),
        equal_potential_max_J_mol=np.max(abs(mu-energy("gamma", cg, t)[1]))*VM))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, default="baseline")
    parser.add_argument("--mesh", choices=MESHES, default="main")
    args = parser.parse_args()
    prepare(args.case, args.mesh)
