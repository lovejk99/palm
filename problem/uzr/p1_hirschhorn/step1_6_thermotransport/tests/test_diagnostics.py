"""Protect completed-profile selection and thermal-flux direction/zero limits."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import numpy as np
from diagnostics import load_completed
from kinetics import evaluate,flux_table
from thermodynamics import END_TIME


class CompletedOutputTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory=Path(self.temp.name)
        self.history=self.directory/'thermotransport.csv'
        self.history.write_text(f'time,mass\n0,1\n{END_TIME},1\n')
        (self.directory/'initial_conditions.csv').write_text('r_m,c\n0,.22\n.00217,.22\n')
        self.profile=self.directory/'thermotransport_profile_0002.csv'
        self.profile.write_text('x,c\n0,.22\n.00217,.22\n')

    def test_incomplete_history_rejected(self):
        self.history.write_text('time,mass\n0,1\n10,1\n')
        with self.assertRaisesRegex(RuntimeError,'Incomplete run'):
            load_completed(self.directory)

    def test_newer_stale_profile_not_selected(self):
        stale=self.directory/'thermotransport_profile_9999.csv'
        stale.write_text('x,c\n0,.9\n.00217,.9\n')
        _,data,_,selected=load_completed(self.directory)
        self.assertEqual(selected,self.profile)
        np.testing.assert_array_equal(data['c'],[.22,.22])

    def test_missing_final_profile_rejected(self):
        self.profile.unlink()
        (self.directory/'thermotransport_profile_9999.csv').write_text('x,c\n0,.22\n.00217,.22\n')
        with self.assertRaisesRegex(RuntimeError,'Missing final profile'):
            load_completed(self.directory)

    def test_wrong_mesh_rejected(self):
        self.profile.write_text('x,c\n0,.22\n.003,.22\n')
        with self.assertRaisesRegex(RuntimeError,'different meshes'):
            load_completed(self.directory)


class ThermalFluxTests(unittest.TestCase):
    def test_pure_phase_directions_with_outward_cooling(self):
        # Inward is negative. Positive alpha/beta heats drive outward;
        # the adopted gamma bracket drives inward.
        for temperature,phi,expected_sign in [(900.15,0,1),(975,0,1),(975,1,-1)]:
            mt=float(evaluate(.02,.22,phi,temperature)['M_T'])
            self.assertEqual(np.sign(mt*(-10000)/temperature),expected_sign)

    def test_zero_scale_removes_thermal_only(self):
        active=evaluate(.02,.3,.5,950)
        zero=evaluate(.02,.3,.5,950,thermal_scale=0)
        self.assertEqual(float(zero['M_T']),0)
        self.assertEqual(float(zero['M_c']),float(active['M_c']))

    def test_uniform_temperature_gives_zero_thermal_flux(self):
        data=np.zeros(2,dtype=[(key,float) for key in ('x','c','phi','c_alpha_beta','c_gamma','w','T')])
        data['x']=[0,.00217]
        data['T']=975
        data['c']=.22
        data['c_alpha_beta']=.02
        data['c_gamma']=.22
        data['phi']=1
        table=flux_table(data)
        np.testing.assert_array_equal(table[:,7:12],0)


if __name__=='__main__':
    unittest.main()
