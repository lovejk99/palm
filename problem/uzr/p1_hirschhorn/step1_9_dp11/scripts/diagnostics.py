"""Numerical profile loading and weak KKS diagnostics; no execution or plotting."""
from pathlib import Path
import numpy as np
from thermodynamics import R, VM, END_TIME, energy, switch


def read(path):
    data=np.atleast_1d(np.genfromtxt(path,delimiter=',',names=True))
    if data.dtype.names is None or not len(data):
        raise ValueError(f'Empty or malformed table: {path}')
    if not all(np.all(np.isfinite(data[k])) for k in data.dtype.names):
        raise ValueError(f'Non-finite numeric values: {path}')
    return data


def load_completed(directory,label='optimized',expected_end=END_TIME):
    directory=Path(directory)
    history=read(directory/f'{label}.csv')
    end=float(history['time'][-1])
    if not np.isclose(end,expected_end,rtol=0,atol=1e-6):
        raise RuntimeError(f'Incomplete run: reached {end} s, require {expected_end} s')
    if np.any(np.diff(history['time'])<=0):
        raise RuntimeError('Time history is not strictly increasing')
    profile=profile_at_time(directory,history,end,label)
    if not profile.exists():
        raise RuntimeError(f'Missing final profile for completed run: {profile}')
    data=read(profile)
    initial=read(directory/'initial_conditions.csv')
    if len(data)!=len(initial) or not np.allclose(data['x'],initial['r_m'],rtol=0,atol=1e-14):
        raise RuntimeError('Final profile and initialization use different meshes')
    if np.any(np.diff(data['x'])<=0):
        raise RuntimeError('Final profile mesh is not strictly increasing')
    return history,data,initial,profile


def profile_at_time(directory,history,time,label='optimized'):
    """Require an actually saved time, never interpolate across a burnup kink."""
    hits=np.flatnonzero(np.isclose(history['time'],time,rtol=0,atol=1e-6))
    if len(hits)!=1:
        raise RuntimeError(f'Expected one saved time at {time} s; found {len(hits)}')
    index=int(hits[0])
    path=Path(directory)/f'{label}_profile_{index:04d}.csv'
    if not path.exists():
        raise RuntimeError(f'Missing profile at {time} s: {path}')
    data=read(path)
    row=history[index]
    for field,post in [('T','center_T'),('c','center_c')]:
        if not np.isclose(data[field][0],row[post],rtol=1e-12,atol=1e-12):
            raise RuntimeError(f'Profile/time mismatch in {path}: {field}')
    return path


def crossings(x,values,target):
    result=[float(v) for v in np.asarray(x)[np.asarray(values)==target]]
    for i in np.flatnonzero((values[:-1]-target)*(values[1:]-target)<0):
        result.append(float(x[i]+(target-values[i])/(values[i+1]-values[i])*(x[i+1]-x[i])))
    return sorted(set(result))


def crossing(x,values,target):
    """First radial crossing; an absent phase marker is a result, not a solver failure."""
    found=crossings(x,values,target)
    return found[0] if found else None


def kks_checks(data):
    """Reassemble weak KKS constraints, using two-point quadrature and 2*pi*r."""
    x = data['x']
    dx = np.diff(x)
    residuals = np.zeros((3, len(x)))
    volume = np.zeros(len(x))
    mass = 0.0
    for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
        left, right = (1-xi)/2, (1+xi)/2
        values = {key: left*data[key][:-1]+right*data[key][1:]
                  for key in ['c','phi','c_alpha_beta','c_gamma','w','T']}
        r = left*x[:-1]+right*x[1:]
        weight = dx/2*2*np.pi*r
        h = switch(values['phi'])
        fa = energy('alpha_beta',values['c_alpha_beta'],values['T'])
        fg = energy('gamma',values['c_gamma'],values['T'])
        errors = np.array([(1-h)*values['c_alpha_beta']+h*values['c_gamma']-values['c'],
                           fa[1]-fg[1], fa[1]-values['w']])
        residuals[:,:-1] += errors*left*weight
        residuals[:,1:] += errors*right*weight
        volume[:-1] += left*weight
        volume[1:] += right*weight
        mass += np.dot(weight, values['c'])
    residuals /= volume
    residuals[1:] /= R*data['T']/VM
    maxima = np.max(np.abs(residuals), axis=1)
    h = switch(data['phi'])
    nodal_balance = (1-h)*data['c_alpha_beta']+h*data['c_gamma']-data['c']
    nodal_pot = (energy('alpha_beta',data['c_alpha_beta'],data['T'])[1]
                 -energy('gamma',data['c_gamma'],data['T'])[1])*VM
    return dict(weak_partition_residual=float(maxima[0]),
                weak_equal_potential_residual=float(maxima[1]),
                weak_potential_definition_residual=float(maxima[2]),
                nodal_partition_discrepancy=float(np.max(np.abs(nodal_balance))),
                nodal_potential_discrepancy_J_mol=float(np.max(np.abs(nodal_pot))),
                reconstructed_RZ_mass=float(mass))

