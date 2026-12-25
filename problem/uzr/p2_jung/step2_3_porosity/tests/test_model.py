"""Check porosity, thermal balance, KKS and stored data independently of paper agreement."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from checks import integrate
from comparison import PANELS, curve, inventory, markers, metrics, reference, regions, sample
from diagnostics import heat_balance, kks_checks
from heat import (B_END, CASES, C0, CONSTANTS, DENSE_STEP, END_TIME, MESHES, POWER, RADIUS,
                  REF, ROOT, TIMES, TS, conductivity, directory, homogeneous_profile, porosity,
                  power_density, primitive, read, reduction, weight_fraction)
from thermodynamics import energy, paper_fields, partition, switch, VM


class Model(unittest.TestCase):
    def test_dry_laws(self):
        phi = np.array([0., .25, .5, .75, 1.])
        burnup = np.array([0., .005, .010, .015, B_END])
        for case in CONSTANTS:
            np.testing.assert_array_equal(porosity(case, phi, burnup), np.full(5, CASES[case]))
        p = porosity("phase", phi, burnup)
        expected = np.array([0., .5, 1., 1., 1.])*(.4*phi+.13*(1-phi))
        np.testing.assert_allclose(p, expected)
        np.testing.assert_allclose(reduction(p), (1-p)*np.sqrt(1-p))
        self.assertGreater(porosity("phase", 1.01, B_END), .4)
        with self.assertRaises(ValueError):
            reduction(1.)
        with self.assertRaises(ValueError):
            porosity("phase", phi, -.01)

    def test_composition_and_conductivity(self):
        c = (.1/91.224)/(.1/91.224+.9/238.02891)
        np.testing.assert_allclose(weight_fraction([0, c, 1]), [0, .1, 1])
        k = (17.5*(1-.223)+.0154*950*(1+.0061))/1.161+9.38e-6*950**2
        self.assertAlmostEqual(conductivity(c, 950.), k)
        x = np.linspace(0., 1., 23)
        c = x*238.02891/(x*238.02891+(1-x)*91.224)
        t = np.linspace(900., 1000., len(x))
        loss = x*(17.5*3.84+.0154*1.549*t)/(1+1.61*x)
        np.testing.assert_allclose(conductivity(0., t)-conductivity(c, t), loss, atol=1e-12)

    def test_integrated_heat(self):
        u = np.linspace(0., .95, 3001)
        for case in CONSTANTS:
            p = CASES[case]
            t = homogeneous_profile(u*RADIUS, p, B_END)
            np.testing.assert_allclose(primitive(t)*reduction(p),
                                       power_density(B_END)*RADIUS**2*(1-u**2)/4,
                                       rtol=0, atol=1e-11)
            k = conductivity(C0, t)*reduction(p)
            np.testing.assert_allclose(integrate(u, k, t[-1]), t, rtol=0, atol=1e-6)
        k = np.full_like(u, 32.)
        exact = 905.+POWER*(1-B_END)*(u[-1]**2-u**2)/(4*np.pi*k)
        np.testing.assert_allclose(integrate(u, k, 905.), exact, rtol=0, atol=1e-10)

    def test_initial_partition(self):
        u = np.linspace(0, 1, 51)
        f = paper_fields(u)
        np.testing.assert_allclose(f["eta_alpha"]+f["eta_beta"]+f["phi"], 1.)
        self.assertGreater(f["eta_beta"][0], f["eta_alpha"][0])
        self.assertLess(f["eta_beta"][-1], f["eta_alpha"][-1])
        for case in CASES:
            t = homogeneous_profile(RADIUS*u, porosity(case, f["phi"], 0.))
            ca, cg, w = partition(f["c"], f["phi"], t)
            h = switch(f["phi"])
            np.testing.assert_allclose((1-h)*ca+h*cg, C0, rtol=0, atol=1e-13)
            for phase, c in (("alpha_beta", ca), ("gamma", cg)):
                np.testing.assert_allclose((energy(phase, c, t)[1]-w)*VM, 0, atol=1e-7)

    def test_radial_measures(self):
        u = np.array([0., .24, .76, 1.])
        self.assertAlmostEqual(inventory(u, u), 2/3)
        self.assertAlmostEqual(metrics(u, u)["rms"], np.sqrt(1/3))
        self.assertAlmostEqual(markers(u, 1-u, .75, True)[0]["u"], .25)
        self.assertFalse(markers(u, u, .75, True))
        u = np.arange(11)/10
        c = np.array([.28, .23, .23, .23, .21, .21, .23, .24, .25, .22, .01])
        geo = regions(u, c, u, 975.15-50*u, u, 1-u)
        np.testing.assert_allclose(geo["interior_minimum"]["u_span"], [.4, .5])
        self.assertAlmostEqual(geo["depleted_width_u"], .3)
        self.assertAlmostEqual(geo["inner_end"], .8)
        self.assertAlmostEqual(geo["surface_or_last_c"], .01)


class StoredData(unittest.TestCase):
    def test_controls_and_extraction(self):
        for name in ("kinetics.i", "parameters.i"):
            self.assertEqual((ROOT/"inputs"/name).read_bytes(), (DENSE_STEP/"inputs"/name).read_bytes())
        for panel in PANELS.values():
            self.assertEqual((REF/f"fig{panel}_dense.csv").read_bytes(),
                             (DENSE_STEP/"reference"/f"fig{panel}_zero_porosity.csv").read_bytes())
        pie = reference("fig5a_pie")
        self.assertEqual(len(np.unique(pie[["u", "c"]])), 138)
        self.assertEqual((REF/"fig5a_pie.csv").read_bytes(),
                         (DENSE_STEP/"reference/fig5a_pie.csv").read_bytes())
        for case in CONSTANTS:
            for field in PANELS:
                u, values = curve(case, field)
                self.assertEqual(u[0], 0.)
                self.assertTrue(np.all(np.diff(u) > 0))
                with self.assertRaises(ValueError):
                    sample(u, values, np.array([1.]))
            a = reference(f"fig5c_{case}")
            np.testing.assert_allclose(a["k_W_m_K"], 1000*a["k_W_mm_K"])
            self.assertEqual(sum(a["visible"] == 0), 13 if case == "dense" else 0)
        self.assertEqual(curve("dense", "k_W_m_K")[1][-1], 50.)
        with self.assertRaises(ValueError):
            curve("phase", "c")

    def test_fixed_state_common_boundary(self):
        for case in CONSTANTS:
            a = read(directory(case)/"fixed_state_comparison.csv")
            self.assertEqual(a["u"][-1], min(curve(case, f)[0][-1] for f in ("c", "T_K", "k_W_m_K")))
            for col in ("prescribed_k_T_K", "fixed_c_T_K"):
                self.assertEqual(a[col][-1], a["T_K"][-1])
            np.testing.assert_allclose(a["dry_W_m_K"], a["k0_W_m_K"]*(1-CASES[case])**1.5)

    def test_fresh_solves(self):
        for case in CASES:
            for m in MESHES:
                out = directory(case, m)
                a = read(out/"heat_checks/fresh_comparison.csv")
                np.testing.assert_allclose(a["integral_K"], homogeneous_profile(a["r_m"], a["P"]))
                ic = read(out/"initial_conditions.csv")
                np.testing.assert_allclose(ic["T"], a["PALM_K"], atol=1e-11, rtol=0)
                np.testing.assert_allclose(ic["phi"], .5-.1*ic["r_m"]/RADIUS)
                np.testing.assert_allclose(ic["c"], C0)
                np.testing.assert_allclose(ic["T"], a["integral_K"], atol=2e-4, rtol=0)

    def test_coupled_history(self):
        for case in CASES:
            for m, (nx, dt, cap) in MESHES.items():
                out = directory(case, m)
                h = read(out/"thermal_history.csv")
                self.assertEqual(h["time_s"][-1], END_TIME)
                self.assertTrue(np.all(np.isin(TIMES, h["time_s"])))
                self.assertEqual(h["dt_s"][1], dt)
                self.assertLessEqual(h["dt_s"].max(), cap+1e-6)
                np.testing.assert_allclose(h["mean_c"], C0, atol=1e-12, rtol=0)
                q = read(out/"heat_balance.csv")
                np.testing.assert_allclose(q["source_W_m"], POWER*(1-B_END*h["time_s"]/END_TIME))
                p = read(out/"porosity_history.csv")
                np.testing.assert_allclose(p["center_P"], porosity(case, p["center_phi"], h["burnup"]))
                for col in ("mean_porosity", "mean_reduction", "mean_k", "mean_k0"):
                    np.testing.assert_allclose(p[col+"_minus_reconstructed"], 0., atol=1e-11)
                a = read(out/"final_profile.csv")
                self.assertEqual(len(a), nx+1)
                self.assertAlmostEqual(a["T_K"][-1], TS)
                np.testing.assert_allclose(porosity(case, a["phi"], B_END), a["P"])
                np.testing.assert_allclose(conductivity(a["c"], a["T_K"])*(1-a["P"])**1.5, a["k_W_m_K"])
                data = dict(x=a["r_m"], T=a["T_K"], **{k:a[k] for k in
                            ("c", "phi", "c_alpha_beta", "c_gamma", "w")})
                self.assertAlmostEqual(kks_checks(data)["reconstructed_RZ_mass"]/(np.pi*RADIUS**2), C0)
                self.assertAlmostEqual(heat_balance(data, B_END, case)["heat_reaction_W_m"],
                                       q["heat_reaction_W_m"][-1])
                if case == "dense":
                    report = json.loads((out/"summary.json").read_text())
                    np.testing.assert_allclose(list(report["step2_2_max_abs"].values()), 0., atol=1e-8)

    def test_response_and_refinement(self):
        for case in CASES:
            out = directory(case)
            a, b = [read(directory(case, m)/"final_profile.csv") for m in MESHES]
            dense = read(directory("dense")/"final_profile.csv")
            change = read(out/"dense_comparison.csv")
            fine = read(out/"refinement_comparison.csv")
            for key in (*PANELS, "k_over_k0", "P"):
                np.testing.assert_allclose(change[key], a[key]-dense[key], atol=1e-12)
                np.testing.assert_allclose(fine[key], b[key]-np.interp(b["u"], a["u"], a[key]),
                                           atol=1e-12)


if __name__ == "__main__":
    unittest.main()
