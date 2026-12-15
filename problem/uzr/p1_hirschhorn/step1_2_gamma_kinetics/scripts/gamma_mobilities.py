"""Gamma diffusion data from Li 2010, with conversions for PALM.

Use tracer_diffusivities(c_gamma, temperature) for just the two tracer D* values.
Use evaluate(...) for the existing six-property PALM interface. Its thermal
property is a separate preview for Step 1.6; it does not enter chemical diffusion.
ReadMe.md gives the original coefficients, citation chain, units, and limitations.
"""

import math

R = 8.31446261815324  # J/(mol K)
VM = 1.249e-5  # m^3/mol, change with the later problem's volume convention
HEAT_U = 15060.0  # J/mol, rounded Mohanty average in Plan.md
HEAT_ZR = -105400.0  # J/mol
PROPERTIES = ("beta_U_gamma", "beta_Zr_gamma", "M_c_gamma", "M_T_gamma",
              "D_U_star_gamma", "D_Zr_star_gamma")
UNITS = ("m^2 mol/(J s)", "m^2 mol/(J s)", "m^5/(J s)", "m^2/s",
         "m^2/s", "m^2/s")


def tracer_diffusivities(c_gamma, temperature):
    """Return (D_U*, D_Zr*) in m^2/s from Li Eqs. 1-3 and Table 2.

    These are bcc-phase functions, not a phase-stability test or an alloy
    interdiffusion coefficient. Pure-host endpoints are allowed. The signed
    Q parameters include both -activation_energy and R*T*log(prefactor).
    """
    if (not math.isfinite(c_gamma) or not 0 <= c_gamma <= 1
            or not math.isfinite(temperature) or temperature <= 0):
        raise ValueError("Require finite 0 <= c_gamma <= 1 and finite T > 0")
    c, t = c_gamma, temperature
    rt = R*t
    # Pure-host end members, directly transcribed from Li Table 2.
    q_u_in_u = -107943.2-135.2*t
    q_zr_in_u = -68383.1-206.3*t
    q_u_in_zr = rt*math.log(3.6e-5*math.exp(-242400/rt)
                           +5.3e-10*math.exp(-82300/rt))
    q_zr_in_zr = rt*math.log(3.2e-7*math.exp(-167746/rt)
                            +1.14e-10*math.exp(-73741/rt))
    interactions_u = (-23537.87-54.27*t, 312070.48-176.99*t,
                      -252306.31+187.94*t, 6979.57)
    interactions_zr = (-277639.59+166*t, -81672.40+23.04*t,
                       -42148.42+36.49*t, 735973.01)
    x = 1-2*c  # Li's x_U - x_Zr, with x_U = 1-c.
    q_u = ((1-c)*q_u_in_u+c*q_u_in_zr
           +c*(1-c)*sum(value*x**order for order, value in enumerate(interactions_u)))
    q_zr = ((1-c)*q_zr_in_u+c*q_zr_in_zr
            +c*(1-c)*sum(value*x**order for order, value in enumerate(interactions_zr)))
    return math.exp(q_u/rt), math.exp(q_zr/rt)


def evaluate(c_gamma, temperature, vm=VM):
    """Return the six original PALM properties; retain the Step 1.3 API."""
    if not math.isfinite(vm) or vm <= 0:
        raise ValueError("Require finite Vm > 0")
    d_u, d_zr = tracer_diffusivities(c_gamma, temperature)
    c, rt = c_gamma, R*temperature
    beta_u, beta_zr = d_u/rt, d_zr/rt
    chemical = vm*c*(1-c)*(c*beta_u+(1-c)*beta_zr)
    thermal = c*(1-c)*(beta_u*HEAT_U-beta_zr*HEAT_ZR)
    return dict(zip(PROPERTIES, (beta_u, beta_zr, chemical, thermal,
                                 d_u, d_zr)))
