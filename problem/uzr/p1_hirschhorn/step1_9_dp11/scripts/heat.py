"""Kim conductivity, Galloway heat source, and independent radial heat solution."""
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
RADIUS=.002170
SURFACE_T=910.15
POWER=25000.0
B_END=.077
END_TIME=50383872.0
M_U=238.02891
M_ZR=91.224
BURNUPS=np.array([0,.0075,.015,.036,.077])
from config import PINS


def correction(b):
    return np.interp(b,[0,.0075,.015],[1,.5,.7])


def weight_fraction(c):
    return c*M_ZR/(c*M_ZR+(1-c)*M_U)


def coefficients(c):
    x=weight_fraction(np.asarray(c));s=np.sqrt(1-x)
    a0=(1-s)*8.853+s*((1-x)*21.73+x*(-102+200.1*x-109.2*x*x))
    a1=(1-s)*.007082+s*((1-x)*.01591+x*(.009435-.02093*x))
    a2=(1-s)*2.533e-6+s*((1-x)*5.907e-6+x*3.459e-5)
    am1=(1-s)*2992
    return a0,a1,a2,am1


def conductivity(c,t,b=0):
    a0,a1,a2,am1=coefficients(c)
    return correction(b)*(a0+a1*t+a2*t*t+am1/t)


def power_density(c,b,pin="dp11"):
    return PINS[pin]["power_W_m"]*(1-b)/(np.pi*RADIUS**2)*(1.248345-1.128840*c)


def homogeneous_profile(r,b=0,c=.22,pin="dp11"):
    """Exact Kirchhoff transform for spatially uniform composition/source.

    Integral(Ts,T) k(theta,c,B) dtheta = q(R^2-r^2)/4. This supplies a
    heat-equilibrated starting temperature without solving a diffusion PDE.
    """
    r=np.asarray(r,float)
    a0,a1,a2,am1=coefficients(c)
    q=power_density(c,b,pin)
    def integral(t):
        ts=PINS[pin]["surface_T_K"]
        return correction(b)*(a0*(t-ts)+a1*(t*t-ts*ts)/2+a2*(t**3-ts**3)/3+am1*np.log(t/ts))
    target=q*(RADIUS**2-r*r)/4
    lo=np.full_like(r,PINS[pin]["surface_T_K"]);hi=np.full_like(r,1400.0)
    if np.any(target<0) or np.any(integral(hi)<target):
        raise ValueError('Radial heat solution outside its bracket')
    for _ in range(55):
        mid=(lo+hi)/2
        below=integral(mid)<target
        lo=np.where(below,mid,lo);hi=np.where(below,hi,mid)
    return (lo+hi)/2



if __name__=='__main__':
    for b in BURNUPS:
        print(f'B={b:.4f}: frozen-composition center = {float(homogeneous_profile(0,b)):.8f} K')
