"""Check equations, extracted coordinates and numerical bookkeeping on saved data."""
import json
from pathlib import Path
import sys
import unittest
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from comparison import curve, inventory, markers, metrics, reference, sample
from diagnostics import heat_balance, kks_checks
from digitize import coordinates
from heat import (B_END, CASES, C0, END_TIME, POWER, RADIUS, REF, REVIEW, ROOT,
                  SENSITIVITIES, checkpoints,
                  TIMES, TS, conductivity, directory, homogeneous_profile,
                  power_density, primitive, read, weight_fraction)
from kinetics import evaluate
from review import FINAL_POWER, heat_at_fixed_composition, integrate_temperature, material_probes
from thermodynamics import VM, energy, paper_fields, partition, switch


def fig3a_squares():
    """Independent read of the repeated experimental symbols in Fig. 3a."""
    axes = json.loads((REF/"fig3_digitization.json").read_text())["panels"]["3a"]
    points = []
    for e in ET.parse(REF/"jung_fig3_page.svg").iter():
        d = e.get("d", "")
        if not ("fill:rgb(0%,0%,0%)" in e.get("style", "") and e.get("transform")
                and d.count("L") == 3 and " Z " in d):
            continue
        corners = np.fromstring(d.split(" Z ")[0].replace("M", " ").replace("L", " "),
                                sep=" ").reshape(4, 2)
        affine = np.fromstring(e.get("transform")[7:-1], sep=",").reshape(3, 2)
        xy = corners @ affine[:2] + affine[2]
        x, y = xy.mean(axis=0)
        if 94 < x < 250 and 70 < y < 187 and np.all(abs(np.ptp(xy, axis=0)-2.48) < .04):
            points.append((x, y))
    return np.column_stack(coordinates(np.array(points), axes))


class DenseAlloy(unittest.TestCase):
    def test_mass_fraction_and_correlation(self):
        c = (.1/91.224)/(.1/91.224+.9/238.02891)
        np.testing.assert_allclose(weight_fraction([0, c, 1]), [0, .1, 1], atol=1e-15)
        self.assertAlmostEqual(conductivity(0., 1000.), 17.5+15.4+9.38)
        expected = (17.5*(1-.223)+.0154*950*(1+.0061))/1.161+9.38e-6*950**2
        self.assertAlmostEqual(conductivity(c, 950.), expected)
        with self.assertRaises(ValueError):
            weight_fraction(-.01)

    def test_heat_integral(self):
        t = np.linspace(900., 995., 20)
        derivative = (primitive(t+.01)-primitive(t-.01))/.02
        np.testing.assert_allclose(derivative, conductivity(C0, t), rtol=1e-10)
        x = np.linspace(0, RADIUS, 51)
        for b in (0, B_END):
            profile = homogeneous_profile(x, b)
            np.testing.assert_allclose(primitive(profile), power_density(b)*(RADIUS**2-x*x)/4,
                                       rtol=0, atol=1e-11)
            self.assertAlmostEqual(profile[-1], TS)

    def test_thermal_and_phase_initialization(self):
        u = np.linspace(0, 1, 101)
        f = paper_fields(u)
        np.testing.assert_allclose(f["eta_alpha"]+f["eta_beta"]+f["phi"], 1)
        np.testing.assert_allclose(f["T_K"][[0, -1]], [990, 900])
        self.assertGreater(f["eta_beta"][0], f["eta_alpha"][0])
        self.assertLess(f["eta_beta"][-1], f["eta_alpha"][-1])
        t = homogeneous_profile(RADIUS*u)
        ca, cg, w = partition(f["c"], f["phi"], t)
        h = switch(f["phi"])
        np.testing.assert_allclose((1-h)*ca+h*cg, C0, rtol=0, atol=1e-13)
        for phase, composition in (("alpha_beta", ca), ("gamma", cg)):
            np.testing.assert_allclose((energy(phase, composition, t)[1]-w)*VM, 0, atol=1e-7)

    def test_part1_transport_inputs(self):
        old = ROOT.parents[1]/"p1_hirschhorn/step1_9_dp11/inputs"
        for name in ("parameters.i", "kinetics.i"):
            self.assertEqual((ROOT/"inputs"/name).read_bytes(), (old/name).read_bytes())

    def test_radial_measures_and_marker(self):
        u = np.array([0., .24, .76, 1.])
        self.assertAlmostEqual(inventory(u, u), 2/3)
        self.assertAlmostEqual(metrics(u, u)["rms"], np.sqrt(1/3))
        self.assertAlmostEqual(markers(u, 1-u, .75, True)[0]["u"], .25)
        self.assertFalse(markers(u, u, .75, True))

    def test_clipping_and_units(self):
        a = reference("fig5c_zero_porosity")
        np.testing.assert_allclose(a["k_W_m_K"], 1000*a["k_W_mm_K"])
        u, k = curve("k_W_m_K")
        self.assertEqual(k[-1], 50.)
        self.assertEqual(len(k)-1, np.sum(a["visible"]))
        self.assertLess(u[-1], a["u"][-1])
        with self.assertRaises(ValueError):
            sample(u, k, np.array([1.]))

    def test_repeated_symbols_and_legend(self):
        a = fig3a_squares()
        data = reference("fig5a_pie")
        b = np.column_stack([data["u"], data["c"]])
        self.assertEqual(a.shape, b.shape)
        self.assertEqual(len(np.unique(b, axis=0)), len(b))
        # Check transcription of the same points to within one SVG step per plot.
        np.testing.assert_allclose(a, b, atol=2/256/100, rtol=0)
        print(f"Fig. 3a/5a repeated PIE centers: {len(b)}, maximum |du|, |dc| =",
              np.max(abs(a-b), axis=0))

    def test_saved_frozen_runs(self):
        for case in CASES:
            root = directory(case)/"heat_checks"
            for name, b in (("fresh", 0.), ("end", B_END)):
                a = read(root/f"{name}_comparison.csv")
                np.testing.assert_allclose(a["integral_K"], homogeneous_profile(a["r_m"], b))
                np.testing.assert_allclose(a["PALM_K"]-a["integral_K"], a["difference_K"])
                np.testing.assert_allclose(a["PALM_K"], a["integral_K"], atol=1e-4, rtol=0)

    def test_saved_history_and_conservation(self):
        for case, (nx, dt, cap) in CASES.items():
            out = directory(case)
            hist = read(out/"thermal_history.csv")
            self.assertEqual(hist["time_s"][-1], END_TIME)
            self.assertTrue(np.all(np.isin(TIMES, hist["time_s"])))
            self.assertEqual(hist["dt_s"][1], dt)
            self.assertLessEqual(hist["dt_s"].max(), cap+1e-6)
            np.testing.assert_allclose(hist["mean_c"], C0, atol=1e-12, rtol=0)
            balance = read(out/"heat_balance.csv")
            np.testing.assert_allclose(balance["source_W_m"], POWER*(1-B_END*hist["time_s"]/END_TIME))
            a = read(out/"final_profile.csv")
            self.assertEqual(len(a), nx+1)
            np.testing.assert_allclose(conductivity(a["c"], a["T_K"]), a["k_W_m_K"])
            data = dict(x=a["r_m"], T=a["T_K"], **{k: a[k] for k in
                        ("c", "phi", "c_alpha_beta", "c_gamma", "w")})
            residuals = kks_checks(data)
            self.assertAlmostEqual(residuals["reconstructed_RZ_mass"]/(np.pi*RADIUS**2), C0)
            self.assertAlmostEqual(heat_balance(data, B_END)["heat_reaction_W_m"],
                                   balance["heat_reaction_W_m"][-1])
            self.assertAlmostEqual(inventory(a["u"], a["c"]), hist["mean_c"][-1])


class Reexamination(unittest.TestCase):
    """Numerical and provenance checks only. No acceptance criterion on paper data."""

    def test_compiled_material_values(self):
        for values in material_probes().values():
            self.assertAlmostEqual(values["power_W_m"], FINAL_POWER, places=7)
            self.assertAlmostEqual(values["PALM_W_m_K"], values["python_W_m_K"], places=11)

    def test_bound_and_inversion(self):
        x = np.linspace(0, 1, 101)
        c = x*238.02891/(x*238.02891+(1-x)*91.224)
        t = np.linspace(900., 990., len(x))
        loss = x*(17.5*3.84+.0154*1.549*t)/(1+1.61*x)
        np.testing.assert_allclose(conductivity(0, t)-conductivity(c, t), loss, atol=1e-12)
        data = read(REVIEW/"constitutive_comparison.csv")
        w, t = data["inferred_W_Zr"], data["T_K"]
        inverse = ((17.5*(1-2.23*w)+.0154*t*(1+.061*w))/(1+1.61*w)+9.38e-6*t*t)
        np.testing.assert_allclose(inverse, data["fig5c_W_m_K"], atol=1e-11, rtol=0)
        probe = data["dense_W_m_K"]+data["inferred_P_Na"]*(
            data["sodium_05_W_m_K"]-data["dense_W_m_K"])/.05
        np.testing.assert_allclose(probe, data["fig5c_W_m_K"], atol=1e-11, rtol=0)

    def test_quadrature_against_exact_temperatures(self):
        # Test an interior anchor with a nonzero offset above the surface temperature.
        u = np.linspace(0, .92, 3001)
        k = 33.
        calculated = integrate_temperature(u, np.full_like(u, k), 908.)
        np.testing.assert_allclose(calculated, 908+FINAL_POWER*(u[-1]**2-u*u)/(4*np.pi*k),
                                   rtol=0, atol=1e-10)
        for c in (0., C0):
            exact = homogeneous_profile(u*RADIUS, B_END, c)
            by_c = heat_at_fixed_composition(u, np.full_like(u, c), exact[-1])
            np.testing.assert_allclose(by_c, exact, atol=1e-6, rtol=0)

    def test_common_support_and_anchor(self):
        d = read(REVIEW/"temperature_comparison.csv")
        self.assertEqual(d["u"][-1], min(curve(k)[0][-1] for k in ("c", "T_K", "k_W_m_K")))
        for key in ("from_fig5c_K", "from_fig5a_k0_K"):
            self.assertEqual(d[key][-1], d["fig5b_K"][-1])
        self.assertLess(d["u"][-1], 1.)

    def test_single_change_runs(self):
        base = read(directory("main")/"initial_conditions.csv")
        for case in SENSITIVITIES:
            out = directory(case)
            h = read(out/"thermal_history.csv")
            config = json.loads((out/"case.json").read_text())
            cmd = json.loads((out/"dense_command.json").read_text())
            self.assertEqual(config["nx"], CASES["main"][0])
            self.assertEqual(config["chemical_divisor"], 1 if case == "eq13" else 5)
            self.assertTrue(np.all(np.isin(checkpoints(case), h["time_s"])))
            self.assertEqual(h["time_s"][-1], END_TIME/(2 if case == "half_time" else 1))
            self.assertAlmostEqual(h["burnup"][-1], B_END)
            np.testing.assert_allclose(h["mean_c"], .225 if case == "inventory" else C0,
                                       atol=1e-12, rtol=0)
            heat = read(out/"heat_balance.csv")
            np.testing.assert_allclose(heat["source_W_m"], POWER*(1-h["burnup"]), rtol=1e-11)
            ic = read(out/"initial_conditions.csv")
            if case != "inventory":
                np.testing.assert_array_equal(base, ic)
            if case == "eq13":
                expr, = [a.split("=", 1)[1] for a in cmd if a.startswith("Materials/chemical_mobility/")]
                self.assertIn("expression = '"+expr+"/5'", (ROOT/"inputs/kinetics.i").read_text())
            else:
                self.assertFalse(any(a.startswith("Materials/") for a in cmd))
            final = read(out/"final_profile.csv")
            flux = read(out/"final_flux.csv")
            # Reconstruct a Gauss point independently of analyze.py's case selection.
            w = (1+1/np.sqrt(3))/2
            def left(field):
                return w*final[field][0]+(1-w)*final[field][1]
            props = evaluate(left("c_alpha_beta"), left("c_gamma"), left("phi"), left("T_K"))
            self.assertAlmostEqual(flux["M_c_m5_J_s"][0]/props["M_c"], 5 if case == "eq13" else 1)
            self.assertAlmostEqual(flux["M_T_m2_s"][0]/props["M_T"], 1)


if __name__ == "__main__":
    unittest.main()
