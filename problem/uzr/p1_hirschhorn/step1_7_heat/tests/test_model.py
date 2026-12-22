"""Physical limiting cases, independent energy evaluation, and data-integrity guards."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'scripts'))
sys.path.append(str(ROOT.parent/'step1_1_thermo/scripts'))
from run import execute
from heat import (RADIUS,SURFACE_T,POWER,BURNUPS,weight_fraction,conductivity,
                  correction,power_density,homogeneous_profile)
from thermodynamics import energy
from free_energies import evaluate
from diagnostics import read,load_completed,profile_at_time,crossing,crossings


class HeatModel(unittest.TestCase):
    def test_pure_component_limits(self):
        for t in (900.15,1015,1100):
            self.assertAlmostEqual(float(conductivity(0,t)),21.73+.01591*t+5.907e-6*t*t,places=12)
            self.assertAlmostEqual(float(conductivity(1,t)),8.853+.007082*t+2.533e-6*t*t+2992/t,places=12)
        self.assertAlmostEqual(float(weight_fraction(.22)),.22*91.224/(.22*91.224+.78*238.02891),places=14)
        np.testing.assert_allclose(correction(BURNUPS),[1,.5,.7,.7],rtol=0,atol=1e-15)

    def test_kirchhoff_profile_satisfies_radial_flux(self):
        r=np.linspace(.1*RADIUS,.9*RADIUS,15)
        dr=RADIUS*1e-5
        for b in BURNUPS:
            t=homogeneous_profile(r,b)
            numerical_gradient=(homogeneous_profile(r+dr,b)-homogeneous_profile(r-dr,b))/(2*dr)
            flux=-conductivity(.22,t,b)*numerical_gradient
            np.testing.assert_allclose(flux,power_density(.22,b)*r/2,rtol=2e-7,atol=1e-6)
            self.assertAlmostEqual(float(homogeneous_profile(RADIUS,b)),SURFACE_T,places=10)

    def test_redistribution_preserves_printed_power_factor(self):
        xi,wi=np.polynomial.legendre.leggauss(12)
        r=RADIUS*(xi+1)/2;weights=wi*RADIUS/2*2*np.pi*r
        c=.22+.06*(2*(r/RADIUS)**2-1)
        self.assertAlmostEqual(float(np.dot(weights,c)/(np.pi*RADIUS**2)),.22,places=14)
        for b in BURNUPS:
            total=np.dot(weights,power_density(c,b))
            self.assertAlmostEqual(float(total/(POWER*(1-b))),1.0000002,places=13)

    def test_free_energies_across_temperature_branches(self):
        for phase in ('alpha_beta','gamma'):
            for t in (900.15,954.999,955.001,1015,1048.999,1049.001,1100):
                for c in (.1,.22,.5,.8):
                    np.testing.assert_allclose(energy(phase,c,t),evaluate('simplified_'+phase,c,t),
                                               rtol=1e-12,atol=1e-4)


class DataIntegrity(unittest.TestCase):
    def setUp(self):
        cache=ROOT/'.cache';cache.mkdir(exist_ok=True)
        self.temp=tempfile.TemporaryDirectory(dir=cache)
        self.directory=Path(self.temp.name)
    def tearDown(self):
        self.temp.cleanup()
    def test_absent_and_multiple_phase_markers_are_results(self):
        x=np.array([0.,1.,2.])
        self.assertIsNone(crossing(x,np.array([.2,.3,.4]),.75))
        self.assertEqual(crossings(x,np.array([1.,.5,1.]),.75),[.5,1.5])
    def test_zero_exit_incomplete_solver_is_rejected(self):
        path=self.directory/'fake.csv'
        code=f'from pathlib import Path; Path({str(path)!r}).write_text("time,value\\n0,1\\n")'
        with self.assertRaisesRegex(RuntimeError,'Incomplete solver output'):
            execute([sys.executable,'-c',code],self.directory,'fake',10)
    def test_nonfinite_table_rejected(self):
        path=self.directory/'bad.csv';path.write_text('x,T\n0,nan\n')
        with self.assertRaisesRegex(ValueError,'Non-finite'):
            read(path)
    def test_incomplete_run_rejected(self):
        (self.directory/'coupled_heat.csv').write_text('time,T\n0,900\n10,901\n')
        with self.assertRaisesRegex(RuntimeError,'Incomplete run'):
            load_completed(self.directory)
    def test_missing_burnup_time_rejected(self):
        history=np.array([(0,900.,.22),(10,901.,.22)],dtype=[('time',float),('center_T',float),('center_c',float)])
        with self.assertRaisesRegex(RuntimeError,'Expected one saved time'):
            profile_at_time(self.directory,history,5)
    def test_profile_time_mismatch_rejected(self):
        history=np.array([(0,900.,.22)],dtype=[('time',float),('center_T',float),('center_c',float)])
        (self.directory/'coupled_heat_profile_0000.csv').write_text('x,T,c\n0,901,.22\n1,900,.22\n')
        with self.assertRaisesRegex(RuntimeError,'Profile/time mismatch'):
            profile_at_time(self.directory,history,0)


if __name__=='__main__':
    unittest.main()
