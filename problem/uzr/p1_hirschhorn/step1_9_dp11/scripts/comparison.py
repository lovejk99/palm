"""Curve comparison metrics with explicit overlap domains; no thresholds or writes."""
import numpy as np


def curve_l2(radius, calculated, source_radius, source_values):
    """Exact integrals of piecewise-linear differences; radius input is micrometres."""
    radius, calculated, source_radius, source_values = map(np.asarray,
        (radius,calculated,source_radius,source_values))
    for x,y in ((radius,calculated),(source_radius,source_values)):
        if len(x)<2 or len(x)!=len(y) or np.any(np.diff(x)<=0) or not np.all(np.isfinite(x+y)):
            raise ValueError('Need finite, strictly increasing curves with at least two points')
    lo,hi = max(radius[0],source_radius[0]),min(radius[-1],source_radius[-1])
    if hi<=lo:
        raise ValueError('Curves have no common radial interval')
    grid = np.unique(np.r_[lo,hi,radius[(radius>lo)&(radius<hi)],source_radius[(source_radius>lo)&(source_radius<hi)]])
    model = np.interp(grid,radius,calculated)
    source = np.interp(grid,source_radius,source_values)
    error = model-source
    dx = np.diff(grid)*1e-6
    square = lambda a: float(np.sum(dx*(a[:-1]**2+a[:-1]*a[1:]+a[1:]**2)/3))
    integral,denominator = square(error),square(source)
    return dict(r_min_um=float(lo),r_max_um=float(hi),L2_sqrt_m=float(np.sqrt(integral)),
                radial_RMS=float(np.sqrt(integral/((hi-lo)*1e-6))),
                relative_L2=float(np.sqrt(integral/denominator)) if denominator>0 else None,
                max_absolute_difference=float(np.max(np.abs(error))),
                radius_of_max_difference_um=float(grid[np.argmax(np.abs(error))]))
