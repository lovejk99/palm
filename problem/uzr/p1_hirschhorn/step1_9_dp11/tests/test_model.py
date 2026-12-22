"""Pin-condition propagation, independent heat identities, and data-integrity tests."""
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import numpy as np
from config import PINS,sync_times
from heat import RADIUS,conductivity,power_density,homogeneous_profile
from thermodynamics import prepare,switch
from comparison import curve_l2
from diagnostics import read,crossings
from run import require_final_time


class PinPhysics(unittest.TestCase):
    def test_heat_solution_satisfies_radial_balance_for_both_pins(self):
        # Independent finite-difference flux at interior radii: -k dT/dr = q r/2.
        for pin in PINS:
            for burnup in (0,.0075,PINS[pin]['burnup_end']):
                r = np.array([.15,.5,.85])*RADIUS
                step = 1e-8
                t = homogeneous_profile(r,burnup,pin=pin)
                grad = (homogeneous_profile(r+step,burnup,pin=pin)-homogeneous_profile(r-step,burnup,pin=pin))/(2*step)
                np.testing.assert_allclose(-conductivity(.22,t,burnup)*grad,power_density(.22,burnup,pin)*r/2,rtol=1e-7)

    def test_preparation_uses_pin_temperature_and_uniform_fresh_composition(self):
        cache = ROOT/'.cache';cache.mkdir(exist_ok=True)
        centers = []
        for pin in PINS:
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                with contextlib.redirect_stdout(io.StringIO()):
                    prepare(nx=16,output=tmp,pin=pin)
                d = read(Path(tmp)/'initial_conditions.csv')
                self.assertAlmostEqual(d['T'][-1],PINS[pin]['surface_T_K'],places=10)
                np.testing.assert_allclose(d['c'],.22,rtol=0,atol=1e-14)
                h = switch(d['phi'])
                np.testing.assert_allclose((1-h)*d['c_alpha_beta']+h*d['c_gamma'],d['c'],rtol=0,atol=1e-12)
                centers.append(d['T'][0])
        self.assertGreater(centers[1],centers[0])

    def test_burnup_sync_uses_each_pin_duration(self):
        for pin,p in PINS.items():
            b = np.array(sync_times(pin))/p['end_time_s']*p['burnup_end']
            np.testing.assert_allclose(b,p['burnups'][1:],rtol=0,atol=1e-15)
        # Equal burnup is reached faster in the higher-power pin under the stated assumption.
        self.assertAlmostEqual(sync_times('dp11')[0]/sync_times('dp81')[0],24/25,places=14)


class DataIntegrity(unittest.TestCase):
    def test_piecewise_linear_exact_norm_and_overlap(self):
        # Constant source 2, model 2+x on x in [0,1] um; integral(error^2)=1e-6/3.
        result = curve_l2([0,.3,1],[2,2.3,3],[-1,0,.7,1,2],[2,2,2,2,2])
        self.assertAlmostEqual(result['L2_sqrt_m'],np.sqrt(1e-6/3),places=13)
        self.assertAlmostEqual(result['radial_RMS'],np.sqrt(1/3),places=13)
        self.assertAlmostEqual(result['relative_L2'],np.sqrt(1/12),places=13)
        self.assertEqual((result['r_min_um'],result['r_max_um']),(0,1))

    def test_nonoverlapping_curves_are_invalid(self):
        with self.assertRaises(ValueError):curve_l2([0,1],[0,1],[2,3],[0,1])

    def test_absent_and_multiple_crossings_are_results(self):
        x = np.arange(5.)
        self.assertEqual(crossings(x,np.array([1,0,1,0,1]),.5),[.5,1.5,2.5,3.5])
        self.assertEqual(crossings(x,np.ones(5),.5),[])

    def test_zero_exit_does_not_make_incomplete_history_complete(self):
        cache = ROOT/'.cache';cache.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            p = Path(tmp)/'history.csv';p.write_text('time\n0\n10\n')
            with self.assertRaises(RuntimeError):require_final_time(p,PINS['dp11']['end_time_s'])
            require_final_time(p,10)

    def test_nonfinite_data_rejected(self):
        cache = ROOT/'.cache';cache.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            p = Path(tmp)/'bad.csv';p.write_text('x,c\n0,nan\n')
            with self.assertRaises(ValueError):read(p)


if __name__ == '__main__':
    unittest.main()
