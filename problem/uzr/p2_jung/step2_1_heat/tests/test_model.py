"""Numerical identities and file integrity. No tolerance on agreement with Fig. 5b."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from diagnostics import (completed, heat_balance, heat_drop, radial_rms, uniform_grid,
                         visible_curves)
from heat import (CASES, MESHES, POWER, PUBLISHED, QDOT, RADIUS, REF, SURFACE,
                  check_profile, conductivity, source)


class HeatChecks(unittest.TestCase):
    def test_power_and_constant_solution(self):
        self.assertAlmostEqual(QDOT*np.pi*RADIUS**2, 24000*(1-0.036), places=8)
        x = np.array([0., .12, 1.])
        k = np.full(3, 25.)
        u, _, t = uniform_grid(x, k)
        exact = 23136/(4*np.pi*25)*(1-u*u)
        np.testing.assert_allclose(t-SURFACE, exact, atol=1e-11, rtol=0)
        np.testing.assert_allclose(heat_drop(x, k, u), exact, atol=1e-11, rtol=0)

    def test_linear_k_and_truncated_interval(self):
        u = np.linspace(0, .79, 15)
        # k=20*(1+u), primitive proportional to u - log(1+u)
        primitive = u - np.log1p(u)
        expected = POWER/(40*np.pi)*(primitive[-1]-primitive)
        drop = heat_drop(np.array([0., 1.]), np.array([20., 40.]), u)
        np.testing.assert_allclose(drop, expected, atol=1e-12)
        self.assertEqual(drop[-1], 0)

    def test_radial_rms(self):
        u = np.array([0., .02, .71, .86])
        self.assertAlmostEqual(radial_rms(u, u), .86/np.sqrt(3))

    def test_invalid_input(self):
        for u, k in [([0, 1], [0, 2]), ([0, 1], [np.nan, 3]), ([0, 0], [1, 2])]:
            with self.assertRaises(ValueError):
                check_profile(np.array(u), np.array(k))
        with self.assertRaises(ValueError):
            heat_drop(np.array([0, .8]), np.array([10, 12]), np.array([0, 1]))

    def test_calibration_and_full_input(self):
        info = json.loads((REF / "fig5_digitization.json").read_text())
        for case in PUBLISHED:
            for panel in "bc":
                values = source(case, panel)
                ticks = info["panels"][panel]
                x = ticks["x_pt"]
                y = ticks["y_pt"]
                v = ticks["ordinate_ticks"]
                expected = (values["page_x_pt"]-x[0])/(x[-1]-x[0])
                np.testing.assert_allclose(values["u_raw"], expected, atol=1e-13)
                column = "T_K" if panel == "b" else "k_W_mm_K"
                expected = v[0] + (v[-1]-v[0])*(values["page_y_pt"]-y[0])/(y[-1]-y[0])
                np.testing.assert_allclose(values[column], expected, atol=1e-12)
            r, k = conductivity(case)
            np.testing.assert_allclose(k, 1000*values["k_W_mm_K"], rtol=1e-13)
            np.testing.assert_array_equal(r[:-1], values["r_m"][:-1])
            self.assertEqual(r[-1], RADIUS)
            self.assertLess(values["r_m"][-1], RADIUS)

    def test_visible_drop_ignores_outer_annulus(self):
        k = source("zero_porosity", "c")
        t = source("zero_porosity", "b")
        u, d, ref = visible_curves(k, t)
        self.assertEqual((d[-1], ref[-1]), (0., 0.))
        self.assertLess(u[-1], k["u"][-1])
        self.assertAlmostEqual(np.interp(u[-1], k["u"], k["k_W_m_K"]), 50.)
        # Keep the crossing segment, alter everything farther out and shift the
        # temperature datum. Neither change should affect the relative comparison.
        k["k_W_m_K"][np.searchsorted(k["u"], u[-1])+1:] += 10
        t["T_K"] += 25
        v, e, shifted = visible_curves(k, t)
        np.testing.assert_array_equal(v, u)
        np.testing.assert_array_equal(e, d)
        np.testing.assert_allclose(shifted, ref, atol=1e-12)

    def test_completed_heat_balances(self):
        for case in CASES:
            for nx in MESHES:
                with self.subTest(case=case, nx=nx):
                    u, t, x, k, row = completed(case, nx)
                    result = heat_balance(u, t, x, k, row)
                    self.assertAlmostEqual(row["linear_power"], POWER, places=7)
                    self.assertAlmostEqual(row["outward_power"],
                                           result["reconstructed_outward_W_m"], places=6)
                    self.assertAlmostEqual(result["weak_surface_reaction_W_m"], POWER, places=5)
                    self.assertTrue(np.all(np.diff(t) < 0))

    def test_constant_mesh_refinement(self):
        errors = []
        for nx in MESHES:
            u, t, *_ = completed("constant", nx)
            analytic = SURFACE + 23136/(4*np.pi*25)*(1-u*u)
            errors.append(max(abs(t-analytic)))
        self.assertLess(errors[1], errors[0])


if __name__ == "__main__":
    unittest.main()
