"""Pin conditions and independent numerical-study cases; no file writes."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PINS = {
    'dp81': dict(surface_T_K=900.15, power_W_m=24000., burnup_end=.036,
                 end_time_s=24537600., burnups=(0., .0075, .015, .036)),
    'dp11': dict(surface_T_K=910.15, power_W_m=25000., burnup_end=.077,
                 end_time_s=50383872., burnups=(0., .0075, .015, .036, .077)),
}
# Hold the initial step and all other controls fixed in these independent studies.
CASES = {
    'dp11': dict(pin='dp11', nx=1000, dtmax_s=100000., initial_dt_s=10.),
    'mesh_500': dict(pin='dp81', nx=500, dtmax_s=100000., initial_dt_s=10.),
    'mesh_2000': dict(pin='dp81', nx=2000, dtmax_s=100000., initial_dt_s=10.),
    'time_half': dict(pin='dp81', nx=1000, dtmax_s=50000., initial_dt_s=10.),
    'time_quarter': dict(pin='dp81', nx=1000, dtmax_s=25000., initial_dt_s=10.),
}
STUDIES = tuple(name for name in CASES if name != 'dp11')


def directory(name):
    return ROOT/'results' if name == 'dp11' else ROOT/'results/dp81_studies'/name


def sync_times(pin):
    p = PINS[pin]
    return [b/p['burnup_end']*p['end_time_s'] for b in p['burnups'][1:]]
