"""Direct evaluation of Plan.md free energies and analytic c derivatives.

c is Zr atom fraction, T is kelvin, and returned quantities are in J/m^3.
This file only evaluates material functions; it contains no equilibrium solver.
"""

import numpy as np
from numpy.polynomial import Polynomial

R = 8.31446261815324  # J/(mol K)
VM = 1.249e-5  # m^3/mol, Hirschhorn 2019
TREF = 1010.0  # K, simplified gamma mixing terms only
PHASES = ("simplified_alpha_beta", "simplified_gamma", "original_alpha",
          "original_beta", "original_gamma")


def unary_energies(t):
    """SGTE molar energies from Plan.md Appendix A, in J/mol."""
    if not 298.15 <= t < 2128:
        raise ValueError("The common unary range used here is 298.15 <= T < 2128 K")
    g_u_alpha = (-8407.734+130.955151*t-26.9182*t*np.log(t)
          +1.25156e-3*t**2-4.42605e-6*t**3+38568/t) if t < 955 else (
              -22521.8+292.121093*t-48.66*t*np.log(t))
    g_u_beta = (-5156.136+106.976316*t-22.841*t*np.log(t)
          -1.084475e-2*t**2+2.7889e-8*t**3+81944/t) if t < 941.5 else (
              -14327.309+244.16802*t-42.9278*t*np.log(t))
    g_u_gamma = (-752.767+131.5381*t-27.5152*t*np.log(t)
          -8.35595e-3*t**2+9.67907e-7*t**3+204611/t) if t < 1049 else (
              -4698.365+202.685635*t-38.2836*t*np.log(t))
    g_zr_alpha = -7827.595+125.64905*t-24.1618*t*np.log(t)-4.37791e-3*t**2+34971/t
    g_zr_beta = (-525.539+124.9457*t-25.607406*t*np.log(t)-3.40084e-4*t**2
          -9.729e-9*t**3+25233/t-7.6143e-11*t**4)
    return g_u_alpha, g_u_beta, g_u_gamma, g_zr_alpha, g_zr_beta


def evaluate(phase, c, t, vm=VM):
    """Return (f, df/dc, d2f/dc2) using analytic composition derivatives.

    Polynomial differentiation is independent of MOOSE's parsed-expression
    differentiation. Division by vm converts every returned molar quantity to
    the energy-density convention used by the MOOSE materials.
    """
    if phase not in PHASES:
        raise ValueError(f"Unknown phase: {phase}")
    c = np.asarray(c, dtype=float)
    if np.any((c <= 0) | (c >= 1)) or vm <= 0:
        raise ValueError("Require 0 < c < 1 and a positive molar volume")
    g_u_alpha, g_u_beta, g_u_gamma, g_zr_alpha, g_zr_beta = unary_energies(t)
    x = Polynomial([0, 1])
    mix_t = t
    if phase in ("simplified_alpha_beta", "original_alpha"):
        p = (1-x)*g_u_alpha+x*(g_zr_alpha+38000)-7000*x*(1-x)
        if phase == "simplified_alpha_beta":
            p += 24*t-23500
    elif phase == "original_beta":
        p = (1-x)*g_u_beta+x*(g_zr_alpha+3400)+27000*x*(1-x)
    else:
        mix_t = TREF if phase == "simplified_gamma" else t
        y = 1-2*x
        p = ((1-x)*g_u_gamma+x*g_zr_beta+x*(1-x)*(28369.0639-14.741714*mix_t
             +4992.02639*y+2609.10711*y*y))
    rt = R*mix_t
    return np.array([
        p(c)+rt*((1-c)*np.log1p(-c)+c*np.log(c)),
        p.deriv()(c)+rt*(np.log(c)-np.log1p(-c)),
        p.deriv(2)(c)+rt*(1/c+1/(1-c)),
    ])/vm
