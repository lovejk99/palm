"""Independent optimized kinetics, fluxes and Fig. 7 coefficients for reporting.

Li gamma mobilities are imported read-only from Step1_2. Units are SI with
molar heats. Table 2 modifiers use the documented shared-gamma interpretation
by default; chemical mobility alone includes the simplification factor 1/5.
"""
from pathlib import Path
import sys

sys.dont_write_bytecode=True
import numpy as np
from thermodynamics import R, VM, switch, alpha_beta_switch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT.parent/'step1_2_gamma_kinetics/scripts'))
from gamma_mobilities import evaluate as gamma_evaluate


def evaluate(ca,cg,phi,t,thermal_scale=1,*,s_D_beta=2.722,s_gamma=9.981,s_Q_beta=.617,s_Q_gamma=1.395,gamma_thermal_multiplier=None):
    ca,cg,phi,t=np.broadcast_arrays(ca,cg,phi,t)
    gamma=[gamma_evaluate(float(c),float(temp),vm=VM) for c,temp in zip(cg.flat,t.flat)]
    def values(key):
        return np.array([point[key] for point in gamma]).reshape(cg.shape)
    if gamma_thermal_multiplier is None:
        gamma_thermal_multiplier=s_gamma
    alpha=ca/(R*t)*2e-7*np.exp(-170000/(R*t))
    beta=s_D_beta*ca/(R*t)*5.7e-5*np.exp(-180000/(R*t))
    h,hab=switch(phi),alpha_beta_switch(t)
    mt_alpha,mt_beta=-200000*alpha,-s_Q_beta*450000*beta
    mt_gamma=s_Q_gamma*gamma_thermal_multiplier*values('M_T_gamma')
    mc=((1-h)*((1-hab)*VM*alpha+hab*VM*beta)+h*s_gamma*values('M_c_gamma'))/5
    parts=[thermal_scale*(1-h)*(1-hab)*mt_alpha,
           thermal_scale*(1-h)*hab*mt_beta,thermal_scale*h*mt_gamma]
    return dict(beta_U_gamma=s_gamma*values('beta_U_gamma'),beta_Zr_gamma=s_gamma*values('beta_Zr_gamma'),
                M_li_gamma=s_gamma*values('M_c_gamma'),M_c=mc,
                M_T_alpha=mt_alpha,M_T_beta=mt_beta,M_T_gamma=mt_gamma,
                M_T=parts[0]+parts[1]+parts[2],
                M_T_alpha_weighted=parts[0],M_T_beta_weighted=parts[1],
                M_T_gamma_weighted=parts[2])


def flux_table(data,thermal_scale=1,**modifiers):
    """Two Gauss points per element; use FE gradients, no nodal differentiation.

    Positive flux is outward. Natural no-flux boundary conditions are weak
    conditions; do not force extrapolated endpoint gradients to zero.
    """
    dx=np.diff(data['x'])
    if np.any(dx<=0):
        raise ValueError('Flux profile requires increasing radial nodes')
    grad_w=np.diff(data['w'])/dx
    grad_t=np.diff(data['T'])/dx
    rows=[]
    for xi in (-1/np.sqrt(3),1/np.sqrt(3)):
        a,b=(1-xi)/2,(1+xi)/2
        fields={k:a*data[k][:-1]+b*data[k][1:] for k in data.dtype.names}
        props=evaluate(fields['c_alpha_beta'],fields['c_gamma'],fields['phi'],fields['T'],thermal_scale,**modifiers)
        j_c=-props['M_c']*grad_w
        parts=[props[f'M_T_{p}_weighted']*grad_t/fields['T'] for p in ('alpha','beta','gamma')]
        j_t=sum(parts)
        rows.append(np.column_stack((fields['x']*1e6,fields['T'],props['M_c'],props['M_T'],
                    grad_w,grad_t,j_c,*parts,j_t,j_c+j_t)))
    result=np.vstack(rows)
    return result[np.argsort(result[:,0])]


FLUX_HEADER='r_um,T_K,M_c_m5_J_s,M_T_m2_s,grad_w_J_m4,grad_T_K_m,J_chemical_m_s,J_thermal_alpha_m_s,J_thermal_beta_m_s,J_thermal_gamma_m_s,J_thermal_m_s,J_total_m_s'


def effective(data,**modifiers):
    """Fig. 7 convention: per-phase gamma mobility before the chemical factor 1/5.

    Return D in m^2/s and the source-convention Q in kJ/mol. The minus sign
    converts PALM's outward-positive flux convention. Both are evaluated at
    KKS c_gamma, including metastable concentrations where gamma is absent.
    """
    props=evaluate(data['c_alpha_beta'],data['c_gamma'],data['phi'],data['T'],**modifiers)
    d=R*data['T']/(VM*data['c_gamma'])*props['M_li_gamma']
    q=-props['M_T_gamma']*VM/props['M_li_gamma']/1000
    return d,q
