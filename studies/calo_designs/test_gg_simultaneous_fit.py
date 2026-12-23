#!/usr/bin/env python3
"""Focused tests for the E5 simultaneous likelihood and its frozen closure."""

import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import gg_simultaneous_fit as e5  # noqa: E402
import gg_sm_reach as frozen  # noqa: E402


def _shape(mu, sigma, alpha=1.5, n=5.0):
    return {"mu": mu, "sigma": sigma, "alpha_l": alpha, "n_l": n,
            "alpha_r": alpha, "n_r": n, "n_fit": 1000, "converged": True}


def _inputs(full=False):
    edges = e5.bin_edges()
    pp = e5.dscb_bins(edges, _shape(5.20, 0.08, 1.0, 2.0))
    pp = pp / pp.sum()
    z = {"zbb": {"slope": 0.8, "yield": 10_000.0, "n_eff": 1.e6, "slope_sigma": 0.01}}
    if full:
        z = {name: {"slope": slope, "yield": yield_, "n_eff": 1.e6, "slope_sigma": 0.01}
             for name, slope, yield_ in (("zbb", 0.8, 10_000.0), ("zcc", 0.4, 3_000.0),
                                         ("zss", 0.2, 1_500.0), ("zud", 0.1, 20_000.0))}
    return e5.ModelInputs(
        edges=edges,
        shapes={"B0": _shape(5.279, 0.040), "Bs": _shape(5.366, 0.035)},
        signal_yield={"B0": 120.0, "Bs": 400.0},
        pi0pi0_template=pp, pi0pi0_yield=500.0, pi0pi0_mc_rel=0.02,
        z=z, z_weights={"up": 0.116 / 0.272, "down": 0.156 / 0.272})


class TemplateMath(unittest.TestCase):
    def test_expo_bins_normalize_and_match_analytic_cdf(self):
        edges = e5.bin_edges()
        for k in (0.0, 0.05, 0.7, 2.0):
            p = e5.expo_bins(edges, k)
            self.assertAlmostEqual(float(p.sum()), 1.0, places=13)
            u = edges - edges[0]
            width = edges[-1] - edges[0]
            if k == 0.0:
                expected = np.diff(u / width)
            else:
                expected = np.diff((1.0 - np.exp(-k * u)) / (1.0 - np.exp(-k * width)))
            self.assertTrue(np.allclose(p, expected, atol=1e-13))

    def test_expo_bins_derivative_matches_finite_difference(self):
        edges = e5.bin_edges()
        for k in (0.0, 0.7, 2.0):
            p, dp = e5.expo_bins(edges, k, derivative=True)
            h = 1.e-6
            num = (e5.expo_bins(edges, k + h) - e5.expo_bins(edges, k - h)) / (2.0 * h)
            self.assertTrue(np.allclose(dp, num, rtol=2.e-6, atol=2.e-10))

    def test_expo_moments_match_quadrature(self):
        u = np.linspace(0.0, 1.0, 200_001)
        for k in (0.0, 0.5, 2.0):
            w = np.exp(-k * u)
            mean = np.trapezoid(u * w, u) / np.trapezoid(w, u)
            var = np.trapezoid((u - mean) ** 2 * w, u) / np.trapezoid(w, u)
            got_mean, got_var = e5.expo_moments(k, 1.0)
            self.assertAlmostEqual(got_mean, mean, places=7)
            self.assertAlmostEqual(got_var, var, places=7)

    def test_dscb_template_is_normalized_and_derivatives_match(self):
        edges = e5.bin_edges()
        shape = _shape(5.279, 0.040)
        tpl, d_mu, d_sig = e5.dscb_bins(edges, shape, derivatives=True)
        self.assertAlmostEqual(float(tpl.sum()), 1.0, places=13)
        h = 1.e-4
        num_mu = (e5.dscb_bins(edges, shape, mu=shape["mu"] + h)
                  - e5.dscb_bins(edges, shape, mu=shape["mu"] - h)) / (2.0 * h)
        num_sig = (e5.dscb_bins(edges, shape, sigma=shape["sigma"] + h)
                   - e5.dscb_bins(edges, shape, sigma=shape["sigma"] - h)) / (2.0 * h)
        self.assertTrue(np.allclose(d_mu, num_mu, rtol=2.e-4, atol=2.e-9))
        self.assertTrue(np.allclose(d_sig, num_sig, rtol=2.e-4, atol=2.e-9))

    def test_effective_count_and_wilson(self):
        self.assertAlmostEqual(e5.effective_count([1.0, 1.0, 1.0, 1.0]), 4.0)
        self.assertAlmostEqual(e5.effective_count([2.0, 2.0]), 2.0)
        self.assertEqual(e5.effective_count([]), 0.0)
        lo, hi = e5.wilson(0, 10)
        self.assertEqual(lo, 0.0)
        self.assertGreater(hi, 0.0)
        self.assertEqual(e5.wilson(1, 0), (None, None))

    def test_inv_psd_inverts_regular_and_flags_singular(self):
        h = np.array([[2.0, 0.3], [0.3, 1.0]])
        inv, info = e5.inv_psd(h)
        self.assertTrue(np.allclose(inv @ h, np.eye(2), atol=1e-13))
        self.assertEqual(info["n_singular"], 0)
        singular = np.array([[1.0, 1.0], [1.0, 1.0]])
        inv_s, info_s = e5.inv_psd(singular)
        self.assertGreaterEqual(info_s["n_singular"], 1)
        self.assertTrue(np.all(np.isfinite(inv_s)))


class LikelihoodModel(unittest.TestCase):
    def test_prior_covariance_is_the_inverse_information(self):
        inputs = _inputs(full=True)
        pri = e5.PriorConfig(rel_B_Zbb=0.001, rel_f_d=0.017, rel_f_s=0.08,
                             corr_f_d_f_s=-0.633, rel_B_Zcc=0.02, rel_B_down=0.03,
                             rel_B_up=0.05, rel_pi0pi0_bf=0.13,
                             response_mass_sigma=0.001, response_resolution_sigma=0.10)
        model = e5.Model(inputs, e5.ModelConfig(groups=e5.GROUPS, priors=pri, name="test"))
        idx = [model.pos["x_f_d"], model.pos["x_f_s"]]
        cov = np.linalg.inv(model.Q[np.ix_(idx, idx)])
        self.assertAlmostEqual(cov[0, 0], pri.rel_f_d ** 2, places=15)
        self.assertAlmostEqual(cov[1, 1], pri.rel_f_s ** 2, places=15)
        self.assertAlmostEqual(cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1]),
                               pri.corr_f_d_f_s, places=14)
        # f_d and f_s share one correlated block; no other prior is correlated with them.
        for name in model.names:
            if name in ("x_f_d", "x_f_s"):
                continue
            j = model.pos[name]
            self.assertEqual(model.Q[idx[0], j], 0.0)
            self.assertEqual(model.Q[idx[1], j], 0.0)

    def test_expectation_is_positive_and_jacobian_is_exact(self):
        inputs = _inputs(full=True)
        pri = e5.PriorConfig(rel_B_Zbb=0.001, rel_f_d=0.017, rel_f_s=0.08,
                             corr_f_d_f_s=-0.633, rel_B_Zcc=0.02, rel_B_down=0.03,
                             rel_B_up=0.05, rel_pi0pi0_bf=0.13,
                             response_mass_sigma=0.001, response_resolution_sigma=0.10)
        model = e5.Model(inputs, e5.ModelConfig(groups=e5.GROUPS, priors=pri, name="test"))
        rng = np.random.default_rng(20261212)
        phi = model.x0 + 0.02 * rng.normal(size=model.npar)
        mu, jac = model.expectation(phi)
        self.assertTrue(np.all(mu > 0.0))
        self.assertEqual(jac.shape, (len(inputs.edges) - 1, model.npar))
        for j in range(model.npar):
            step = 1.e-5
            hi, lo = phi.copy(), phi.copy()
            hi[j] += step
            lo[j] -= step
            num = (model.expectation(hi, jac=False)[0] - model.expectation(lo, jac=False)[0]) / (2.0 * step)
            scale = max(float(np.max(np.abs(jac[:, j]))), 1.0)
            self.assertLessEqual(float(np.max(np.abs(num - jac[:, j]))), 2.e-4 * scale + 1.e-9,
                                 model.names[j])

    def test_z_total_constrained_removes_the_normalisation_parameter(self):
        inputs = _inputs(full=True)
        model = e5.Model(inputs, e5.ModelConfig(groups=(), z_total="constrained", name="fixed-z"))
        self.assertNotIn("ln_Z_total", model.names)
        self.assertAlmostEqual(model.z_total_yield(model.x0), sum(v["yield"] for v in inputs.z.values()),
                               places=10)

    def test_unknown_nuisance_group_is_rejected(self):
        with self.assertRaises(e5.ModelError):
            e5.Model(_inputs(), e5.ModelConfig(groups=("not_a_group",)))
        with self.assertRaises(e5.ModelError):
            e5.Model(_inputs(), e5.ModelConfig(z_total="sideband"))


class AsimovClosure(unittest.TestCase):
    def test_disabled_nuisances_reproduce_the_frozen_fisher_and_profile(self):
        inputs = _inputs(full=False)
        model = e5.Model(inputs, e5.ModelConfig(groups=(), z_total="free", name="frozen_baseline"))
        yields = [inputs.signal_yield["B0"], inputs.signal_yield["Bs"],
                  inputs.z["zbb"]["yield"], inputs.pi0pi0_yield]
        comps = [model.T_B0, model.T_Bs, model.T_z["zbb"], inputs.pi0pi0_template]
        asimov = model.expectation(model.x0, jac=False)[0]
        frozen_asimov = frozen.asimov(comps, yields)
        expected = sum(y * c for y, c in zip(yields, comps))
        self.assertTrue(np.allclose(asimov, expected, rtol=1e-13, atol=1e-12))
        summary = e5.asimov_summary(model, {"B0": yields[0], "Bs": yields[1], "Z_total": yields[2]},
                                     profile_intervals=False, profile_ul_fit=False)
        self.assertAlmostEqual(summary["Z_B0"] / frozen_asimov["Z_B0"], 1.0, places=5)
        self.assertAlmostEqual(summary["Z_Bs"] / frozen_asimov["Z_Bs"], 1.0, places=5)
        for key in ("B0", "Bs"):
            self.assertAlmostEqual(summary["sigma_N"][key] / frozen_asimov["sigma_N"][key], 1.0, places=7)
        self.assertAlmostEqual(summary["expected_ul_B0"]["fisher"]["events"] /
                               frozen_asimov["ul_events_B0"], 1.0, places=7)

    def test_ul_floor_is_applied_at_three_events(self):
        inputs = _inputs(full=False)
        model = e5.Model(inputs, e5.ModelConfig(groups=(), z_total="free", name="tiny"))
        ul = e5.fisher_ul(model, 0.0)
        self.assertEqual(ul["events"], e5.UL_FLOOR_EVENTS)
        self.assertTrue(ul["floor_applied"])


class CalibrationInput(unittest.TestCase):
    def test_calibrated_response_requires_a_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "response.json"
            path.write_text(json.dumps({"status": "hypothesis_only",
                                        "mass_scale_relative_sigma": 0.001,
                                        "resolution_relative_sigma": 0.1}))
            out = e5.load_response_calibration(path)
            self.assertEqual(out["status"], "hypothesis_only")
            path.write_text(json.dumps({"status": "calibrated",
                                        "mass_scale_relative_sigma": 0.001,
                                        "resolution_relative_sigma": 0.1}))
            with self.assertRaises(e5.ModelError):
                e5.load_response_calibration(path)


if __name__ == "__main__":
    unittest.main()


OUTPUT = HERE.parents[1] / "docs/data/gg_simultaneous_fit_20261212.json"


@unittest.skipUnless(OUTPUT.exists(), "E5 pilot output is not available")
class RecordedPilot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = json.loads(OUTPUT.read_text())

    def test_every_working_point_closes(self):
        self.assertEqual(self.result["status"], "e5_pilot_not_frozen")
        self.assertEqual(len(self.result["points"]), 11)
        self.assertEqual(self.result["json_non_finite_replaced_by_null"], 0)
        for key, point in self.result["points"].items():
            closure = point["closure"]
            self.assertTrue(closure["passed"], key)
            self.assertEqual(closure["n_failed"], 0, key)
            self.assertLess(closure["max_rel_diff_numeric"], 1.e-6, key)

    def test_best_stress_is_not_promoted_to_the_frozen_baseline(self):
        point = self.result["points"]["best:0.9999"]["scenarios"]["pi0_0p2_eta_1p0"]
        self.assertAlmostEqual(point["frozen_baseline"]["Z_B0"], 5.89241594486929, places=8)
        self.assertAlmostEqual(point["e5_constrained"]["Z_B0"], 5.495883093619187, places=8)
        self.assertLess(point["e5_constrained"]["Z_B0"], point["frozen_baseline"]["Z_B0"])
        self.assertIn("not frozen", self.result["status"].replace("_", " "))

    def test_toys_are_exploratory_and_report_failures(self):
        for point in self.result["points"].values():
            for scenario in point["scenarios"].values():
                toy = scenario["toys"]
                self.assertEqual(toy["n_toys"], 40)
                for truth in toy["truths"].values():
                    for modes in truth["likelihoods"].values():
                        for summary in modes.values():
                            self.assertLessEqual(summary["n_ok"], summary["n_toys"])
                            self.assertTrue(all(reason.startswith("fit_not_converged")
                                                for reason in summary["fit_failures"]))
