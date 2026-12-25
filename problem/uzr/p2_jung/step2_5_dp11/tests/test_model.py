"""Check sodium, thermal balance, KKS and stored data independently of paper agreement."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from checks import crossing_bound
from two_pin import PINS, profile
from run import accepted
from comparison import PROFILES, inventory, markers, metrics, reference, regions, sample
from diagnostics import heat_balance, kks_checks
from heat import (B_END, CASES, C0, DP81, POWER, RADIUS,
                  OUT, initial_c, infiltration, correction, materials, runs,
                  controls, times, target,
                  REF, ROOT, TS, conductivity, directory, homogeneous_profile, porosity,
                  power_density, primitive, read, reduction, weight_fraction)
from thermodynamics import energy, paper_fields, partition, switch, VM


class Model(unittest.TestCase):
    def test_dry_laws(self):
        phi = np.array([0., .25, .5, .75, 1.])
        burnup = np.array([0., .005, .010, .015, B_END])
        p = porosity("baseline", phi, burnup)
        expected = np.array([0., .5, 1., 1., 1.])*(.4*phi+.13*(1-phi))
        np.testing.assert_allclose(p, expected)
        np.testing.assert_allclose(reduction(p), (1-p)*np.sqrt(1-p))
        self.assertGreater(porosity("baseline", 1.01, B_END), .4)
        with self.assertRaises(ValueError):
            reduction(1.)
        with self.assertRaises(ValueError):
            porosity("baseline", phi, -.01)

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
        for p in (0.,.13,.4):
            t = homogeneous_profile(u*RADIUS, p, B_END)
            np.testing.assert_allclose(primitive(t)*reduction(p),
                                       power_density(B_END)*RADIUS**2*(1-u**2)/4,
                                       rtol=0, atol=1e-11)

    def test_initial_partition(self):
        u = np.linspace(0, 1, 51)
        f = paper_fields(u)
        np.testing.assert_allclose(f["eta_alpha"]+f["eta_beta"]+f["phi"], 1.)
        self.assertGreater(f["eta_beta"][0], f["eta_alpha"][0])
        self.assertLess(f["eta_beta"][-1], f["eta_alpha"][-1])
        for case in ("baseline","inventory"):
            f = paper_fields(u,initial_c(case))
            t = homogeneous_profile(RADIUS*u, porosity(case, f["phi"], 0.),c=initial_c(case))
            ca, cg, w = partition(f["c"], f["phi"], t)
            h = switch(f["phi"])
            np.testing.assert_allclose((1-h)*ca+h*cg, initial_c(case), rtol=0, atol=1e-13)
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


    def test_sodium(self):
        b = np.array([0., .005, .01, .0125, .015, .036])
        np.testing.assert_allclose(infiltration(b,.5), [0,0,0,.25,.5,.5])
        self.assertEqual(correction(.4, .05, 1),1.)
        self.assertEqual(correction(.4, 0, 2),1.)
        self.assertGreater(correction(.4, .05, 2),1.)
        self.assertLess(correction(.4, .05, .5),1.)
        # Independent material evaluation using the plan's specified test state.
        x = .23*91.224/(.23*91.224+.77*238.02891)
        k0 = (17.5*(1-2.23*x)+.0154*900*(1+.061*x))/(1+1.61*x)+9.38e-6*900**2
        k_na = 93-.0581*626.85+1.173e-5*626.85**2
        pc = 1+(.15/.762)*(k_na-k0)/(1.163*k0+1.837*k_na)
        m = materials("baseline",.23,900.,.4,.036)
        for key, v in dict(P=.238, P_Na=.05, k0=k0, k_Na=k_na, P_c=pc,
                           k=k0*np.sqrt(.762**3)*pc).items():
            self.assertAlmostEqual(float(m[key]),v,places=12)
        with self.assertRaises(ValueError):
            correction(1.,.25,2.)
        with self.assertRaises(ValueError):
            infiltration(.01,-.1)

    def test_step_retries(self):
        failure = "Time Step 1,\nSolve Did NOT Converge!\nSolve failed, cutting timestep.\n"
        success = "Time Step 1,\n Solve Converged!\n"
        with self.assertRaises(ValueError):
            accepted(failure)
        self.assertEqual(accepted(success),(1,0))
        self.assertEqual(accepted(failure+success),(1,1))
        with self.assertRaises(ValueError):
            accepted(failure+"Time Step 2,\n Solve Converged!")
        with self.assertRaises(ValueError):
            accepted("Time Step 1,\nSolve Did NOT Converge!")


    def test_dp11_schedule(self):
        self.assertEqual(len(runs()),9)
        self.assertEqual(times("baseline"),(0.,6543360.,9815040.,50383872.))
        for case in CASES:
            b = np.asarray(times(case))*B_END/times(case)[-1]
            np.testing.assert_allclose(b,[0,.01,.015,.077])
            np.testing.assert_allclose(infiltration(b,target(case)),[0.,0.,target(case),target(case)],
                                       atol=1e-14)
        self.assertEqual(target("dry"),0)
        self.assertEqual(target("baseline"),.05)
        self.assertEqual(POWER*(1-B_END),23075.)
        self.assertEqual(TS,910.)
        with self.assertRaises(ValueError):
            controls("half_time","refinement")

    def test_crossing_bound(self):
        # Check the bound on a grid independent of any source reading.
        c,t,phi = np.ogrid[0.:1.:41j, 910.:935.15:19j, 0.:1.:11j]
        k = materials("baseline",c,t,phi,B_END)["k"]
        limit = crossing_bound(935.15,.05,.70)
        self.assertLessEqual(k.max(),limit["upper_W_m_K"])
        first = limit["minimum_crossing_u"]
        self.assertAlmostEqual(POWER*(1-B_END)*(1-first**2)/(4*np.pi*limit["upper_W_m_K"]),
                               935.15-TS)


class StoredData(unittest.TestCase):
    def test_transfer_and_figure(self):
        for name in ("kinetics.i","parameters.i","heat_materials.i","heat_check.i"):
            self.assertEqual((ROOT/"inputs"/name).read_bytes(),(DP81/"inputs"/name).read_bytes())
        for key in PROFILES:
            raw = reference(key)
            a = read(OUT/f"fig4_{key}_comparison.csv")
            total = 0.
            for j in np.unique(raw["segment"]):
                part = raw[raw["segment"]==j]
                np.testing.assert_array_equal(np.diff(part["x_px"]),1.)
                u = a["u"][a["segment"]==j]
                np.testing.assert_array_equal(u[[0,-1]],part["u"][[0,-1]])
                total += u[-1]-u[0]
            info = json.loads((OUT/"summary.json").read_text())["comparisons"][key]
            self.assertAlmostEqual(total,info["coverage"])
            np.testing.assert_allclose(a["difference"],a["PALM"]-a["source"])
        with self.assertRaises(ValueError):
            sample(np.array([.2,.4]),np.ones(2),.1)

    def test_pie(self):
        pie = reference("pie")
        d = read(OUT/"pie_comparison.csv")
        np.testing.assert_array_equal(d["u"],pie["u"])
        np.testing.assert_array_equal(d["experimental"],pie["c"])
        np.testing.assert_allclose(d["difference"],d["PALM"]-pie["c"])
        self.assertTrue(np.all((pie["edge_x_px"]>=3)&(pie["edge_y_px"]>=3)))
        raw = json.loads((REF/"fig4_digitization.json").read_text())["paths"]["pie"]
        self.assertEqual(raw["candidates"],len(pie)+len(raw["rejected_xy_and_support_px"]))

    def test_control_and_pins(self):
        d = read(OUT/"dry_comparison.csv")
        np.testing.assert_allclose(d["direct_k"]+d["feedback_k"],d["k_W_m_K"],atol=1e-12)
        a,b = [read(directory(c)/"dp11.csv") for c in ("baseline","dry")]
        for col in ("time","mean_k","center_T","center_c"):
            np.testing.assert_allclose(a[col][a["time"]<=6543360],b[col][b["time"]<=6543360],
                                       atol=1e-10,rtol=1e-12)
        data = read(OUT/"two_pin_profiles.csv")
        for pin in PINS:
            u,y,info,_=profile(pin,"baseline")
            np.testing.assert_allclose(data[f"{pin}_baseline_c"],sample(u,y["c"],data["u"]))
            self.assertAlmostEqual(info["final_c_mean"],info["initial_c"])
        np.testing.assert_allclose(data["dp11_baseline_c"]-data["dp11_dry_c"],
                                   sample(d["u"],d["c"],data["u"]),atol=1e-12)

    def test_fresh_solves(self):
        for case,m in runs():
            with self.subTest(case=case, mesh=m):
                out = directory(case, m)
                a = read(out/"heat_checks/fresh_comparison.csv")
                np.testing.assert_allclose(a["integral_K"], homogeneous_profile(a["r_m"], a["P"], c=initial_c(case)))
                ic = read(out/"initial_conditions.csv")
                np.testing.assert_allclose(ic["T"], a["PALM_K"], atol=1e-11, rtol=0)
                np.testing.assert_allclose(ic["phi"], .5-.1*ic["r_m"]/RADIUS)
                np.testing.assert_allclose(ic["c"], initial_c(case))
                np.testing.assert_allclose(ic["T"], a["integral_K"], atol=200/controls(case,m)[0]**2, rtol=0)

    def test_coupled_history(self):
        for case,m in runs():
            with self.subTest(case=case,mesh=m):
                nx, dt, cap = controls(case,m)
                out = directory(case, m)
                h = read(out/"thermal_history.csv")
                self.assertEqual(h["time_s"][-1], times(case)[-1])
                self.assertTrue(np.all(np.isin(times(case), h["time_s"])))
                self.assertEqual(h["dt_s"][1], dt)
                self.assertLessEqual(h["dt_s"].max(), cap+1e-6)
                np.testing.assert_allclose(h["mean_c"], initial_c(case), atol=1e-12, rtol=0)
                q = read(out/"heat_balance.csv")
                np.testing.assert_allclose(q["source_W_m"], POWER*(1-B_END*h["time_s"]/times(case)[-1]))
                p = read(out/"sodium_history.csv")
                np.testing.assert_allclose(p["center_P"], porosity(case, p["center_phi"], h["burnup"]))
                np.testing.assert_allclose(p["mean_P_Na"],infiltration(h["burnup"],target(case)),atol=1e-12)
                for col in ("mean_P_Na","mean_P_c","mean_k_Na","mean_porosity", "mean_reduction", "mean_k", "mean_k0"):
                    np.testing.assert_allclose(p[col+"_minus_reconstructed"], 0., atol=1e-11)
                a = read(out/"final_profile.csv")
                self.assertEqual(len(a), nx+1)
                self.assertAlmostEqual(a["T_K"][-1], TS)
                np.testing.assert_allclose(porosity(case, a["phi"], B_END), a["P"])
                np.testing.assert_allclose(conductivity(a["c"], a["T_K"])*(1-a["P"])**1.5*a["P_c"], a["k_W_m_K"])
                data = dict(x=a["r_m"], T=a["T_K"], **{k:a[k] for k in
                            ("c", "phi", "c_alpha_beta", "c_gamma", "w")})
                self.assertAlmostEqual(kks_checks(data)["reconstructed_RZ_mass"]/(np.pi*RADIUS**2), initial_c(case))
                self.assertAlmostEqual(heat_balance(data, B_END, case)["heat_reaction_W_m"],
                                       q["heat_reaction_W_m"][-1])


if __name__ == "__main__":
    unittest.main()
