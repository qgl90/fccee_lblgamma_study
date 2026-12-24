#!/usr/bin/env python3
"""Focused tests for the E3 analytic photon-response propagation."""

import math
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import gg_detector_response as e3  # noqa: E402


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _tangent_basis(n):
    helper = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = _unit(np.cross(n, helper))
    v = np.cross(n, u)
    return u, v


def _mc_mass_sigma(e1, e2, psi, rel1, rel2, sig1, sig2, n=200_000, seed=20261212):
    """Exact smearing Monte Carlo using the calo_emulation tangent-plane convention."""
    rng = np.random.default_rng(seed)
    n1 = np.array([0.0, 0.0, 1.0])
    n2 = np.array([math.sin(psi), 0.0, math.cos(psi)])
    u1, v1 = _tangent_basis(n1)
    u2, v2 = _tangent_basis(n2)
    g = rng.normal(size=(n, 8))
    d1 = sig1 * (g[:, 0, None] * u1 + g[:, 1, None] * v1)
    d2 = sig2 * (g[:, 2, None] * u2 + g[:, 3, None] * v2)
    sm1 = _unit(n1 + d1)
    sm2 = _unit(n2 + d2)
    en1 = e1 * (1.0 + rel1 * g[:, 4])
    en2 = e2 * (1.0 + rel2 * g[:, 5])
    dot = np.sum(sm1 * sm2, axis=1)
    mass = np.sqrt(2.0 * en1 * en2 * (1.0 - dot))
    return float(np.std(mass, ddof=1))


class ResolutionModel(unittest.TestCase):
    def test_energy_resolution_formula_and_invalid_inputs(self):
        rel = e3.energy_resolution(1.0, 0.03, 0.005, 0.002)
        self.assertAlmostEqual(float(rel), math.sqrt(0.03 ** 2 + 0.005 ** 2 + 0.002 ** 2), places=15)
        self.assertAlmostEqual(float(e3.energy_resolution(1.e6, 0.03, 0.005, 0.002)),
                               math.sqrt(0.03 ** 2 / 1.e6 + 0.005 ** 2 + 0.002 ** 2 / 1.e12),
                               places=15)
        for energy in (0.0, -1.0, np.nan, np.inf):
            self.assertTrue(np.isnan(float(e3.energy_resolution(energy, 0.03, 0.005, 0.002))))

    def test_tower_sigma_uses_marginal_variance(self):
        sigma = e3.tower_direction_sigma(1.0, 0.02, "marginal")
        self.assertAlmostEqual(float(sigma), 0.02 / math.sqrt(6.0), places=15)
        self.assertAlmostEqual(float(e3.tower_direction_sigma(0.5, 0.02, "centered")),
                               0.5 * 0.02 / math.sqrt(12.0), places=15)
        self.assertEqual(float(e3.tower_direction_sigma(0.0, 0.02)), 0.0)
        with self.assertRaises(ValueError):
            e3.tower_direction_sigma(1.0, 0.02, "not_a_convention")

    def test_direction_precedence_and_energy_dependence(self):
        tower = {"angular": -1.0, "merge_mode": "tower", "merge_size": 0.02}
        self.assertEqual(e3.direction_kind(tower), "tower_uniform")
        self.assertEqual(e3.direction_kind({"angular": -1.0, "merge_mode": "distance"}), "none")
        energy_design = {"angular": -1.0, "angular_a": 0.78, "angular_b": 0.68,
                         "angular_c": 0.07, "merge_mode": "distance"}
        self.assertEqual(e3.direction_kind(energy_design), "energy_dependent_gaussian")
        expected = 1.e-3 * math.sqrt(0.78 ** 2 / 10.0 + 0.68 ** 2 / 100.0 + 0.07 ** 2)
        self.assertAlmostEqual(float(e3.direction_sigma(energy_design, 10.0, 1.0)), expected, places=15)
        self.assertTrue(np.isnan(float(e3.direction_sigma(energy_design, 0.0, 1.0))))


class OpeningGeometry(unittest.TestCase):
    def test_parallel_and_back_to_back_exactness(self):
        p1 = np.array([0.0, 0.0, 1.0])
        s2h, c2h = e3.opening_geometry(p1, p1)
        self.assertAlmostEqual(s2h, 0.0, places=15)
        self.assertAlmostEqual(c2h, 1.0, places=15)
        s2h, c2h = e3.opening_geometry(p1, -p1)
        self.assertAlmostEqual(s2h, 1.0, places=15)
        self.assertAlmostEqual(c2h, 0.0, places=15)
        s2h, c2h = e3.opening_geometry(p1, np.array([1.0, 0.0, 0.0]))
        self.assertAlmostEqual(s2h, 0.5, places=15)
        self.assertAlmostEqual(c2h, 0.5, places=15)

    def test_mass_and_variance_at_back_to_back(self):
        out = e3.propagate_mass(20.0, 30.0, 1.0, 0.0, 0.01, 0.012, 0.0, 0.0)
        self.assertAlmostEqual(float(out["mass"]), 2.0 * math.sqrt(600.0), places=12)
        expected = math.sqrt(600.0 * (0.01 ** 2 + 0.012 ** 2))
        self.assertAlmostEqual(float(out["sigma"]), expected, places=12)
        self.assertAlmostEqual(float(out["sigma_energy"]), expected, places=12)
        self.assertEqual(float(out["sigma_angle"]), 0.0)

    def test_parallel_photons_have_finite_absolute_width_and_infinite_relative_width(self):
        out = e3.propagate_mass(20.0, 30.0, 0.0, 1.0, 0.01, 0.012, 0.004, 0.005)
        self.assertEqual(float(out["mass"]), 0.0)
        self.assertTrue(np.isfinite(float(out["sigma"])))
        self.assertEqual(float(out["relative"]), math.inf)
        self.assertEqual(float(out["nonlinearity"]), math.inf)
        self.assertFalse(bool(out["linear_regime"]))

    def test_invalid_energy_never_silently_returns_zero(self):
        for e1, e2 in ((0.0, 30.0), (20.0, -1.0), (np.nan, 30.0), (20.0, np.inf)):
            out = e3.propagate_mass(e1, e2, 1.0, 0.0, 0.01, 0.01, 0.001, 0.001)
            self.assertFalse(bool(out["valid"]))
            self.assertTrue(np.isnan(float(out["sigma"])))
            self.assertTrue(np.isnan(float(out["mass"])))

    def test_second_order_shift_reduces_to_jensen_term_back_to_back(self):
        rel = 0.01
        out = e3.propagate_mass(20.0, 30.0, 1.0, 0.0, rel, rel, 0.0, 0.0)
        shift = e3.second_order_mean_shift(out["mass"], out["sigma"], 1.0, 0.0, 0.0, 0.0)
        self.assertAlmostEqual(float(shift), -0.5 * (float(out["sigma"]) / float(out["mass"])) ** 2,
                               places=15)
        bad = e3.second_order_mean_shift(0.0, 1.0, 0.0, 1.0, 0.001, 0.001)
        self.assertFalse(np.isfinite(float(bad)))


class MonteCarloValidation(unittest.TestCase):
    def test_propagation_matches_tangent_plane_smearing(self):
        e1, e2, psi = 20.0, 30.0, math.radians(100.0)
        rel1, rel2, sig1, sig2 = 0.01, 0.012, 0.004, 0.005
        s2h, c2h = e3.opening_geometry(np.array([0.0, 0.0, 1.0]),
                                       np.array([math.sin(psi), 0.0, math.cos(psi)]))
        pred = e3.propagate_mass(e1, e2, s2h, c2h, rel1, rel2, sig1, sig2)
        mc = _mc_mass_sigma(e1, e2, psi, rel1, rel2, sig1, sig2)
        self.assertLess(abs(mc / float(pred["sigma"]) - 1.0), 0.015)

    def test_energy_only_propagation_matches_monte_carlo(self):
        e1, e2, psi = 25.0, 18.0, math.radians(70.0)
        rel1, rel2 = 0.02, 0.03
        s2h, c2h = e3.opening_geometry(np.array([0.0, 0.0, 1.0]),
                                       np.array([math.sin(psi), 0.0, math.cos(psi)]))
        pred = e3.propagate_mass(e1, e2, s2h, c2h, rel1, rel2, 0.0, 0.0)
        mc = _mc_mass_sigma(e1, e2, psi, rel1, rel2, 0.0, 0.0)
        self.assertLess(abs(mc / float(pred["sigma"]) - 1.0), 0.01)


class WeightedStatistics(unittest.TestCase):
    def test_bootstrap_weights_are_event_clustered(self):
        weights = e3.bootstrap_weights(np.array([7, 7, 9, 11]), 20,
                                       np.random.SeedSequence(3))
        self.assertEqual(weights.shape, (20, 4))
        self.assertTrue(np.array_equal(weights[:, 0], weights[:, 1]))
        self.assertTrue(np.all(weights[:, [0, 2, 3]].sum(axis=1) == 3.0))
        self.assertTrue(np.all(weights >= 0.0))

    def test_weighted_percentile_matches_expanded_sample(self):
        values = np.array([5.2, 5.0, 5.4, 5.1])
        weights = np.array([[1, 0, 2, 1], [0, 3, 0, 1]])
        got = e3.weighted_percentile(values, weights, (16.0, 50.0, 84.0))
        for row, w in enumerate(weights):
            expanded = np.repeat(values, w.astype(int))
            expected = np.percentile(expanded, (16.0, 50.0, 84.0))
            self.assertTrue(np.allclose(got[row], expected, atol=1e-12))


if __name__ == "__main__":
    unittest.main()


OUTPUT = HERE.parents[1] / "docs/data/gg_detector_response_20261212.json"
FIGURE = HERE / "figures/gg_detector_response_20261212.png"


@unittest.skipUnless(OUTPUT.exists(), "E3 pilot output is not available")
class RecordedPilot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import json
        cls.result = json.loads(OUTPUT.read_text())

    def test_identity_and_inputs_are_the_recorded_chunk(self):
        self.assertEqual(self.result["status"], "e3_pilot_not_frozen_not_a_likelihood_input")
        self.assertEqual(self.result["truth_kinematics"], "validated_exact_input_entry")
        self.assertTrue(self.result["identity"]["validated"])
        self.assertEqual(self.result["identity"]["failures"], [])
        self.assertEqual(self.result["counts"]["generated_events_processed"], 1000)
        self.assertEqual(self.result["counts"]["truth_matched"]["rows"], 848)
        self.assertEqual(len(self.result["designs"]), 10)

    def test_closure_band_and_linearity_flags(self):
        for name, block in self.result["designs"].items():
            truth = block["truth_closure"]["design"]
            self.assertGreater(truth["observed_over_predicted"]["half68"], 0.85, name)
            self.assertLess(truth["observed_over_predicted"]["half68"], 1.10, name)
            self.assertGreater(truth["pull"]["rms"], 0.85, name)
            self.assertLess(truth["pull"]["rms"], 1.15, name)
            self.assertGreaterEqual(truth["predicted"]["linear_regime_fraction"], 0.99, name)

    def test_tail_fits_are_flagged_not_presented_as_measured(self):
        for block in self.result["designs"].values():
            self.assertTrue(block["dscb"]["design"]["limited"])
            self.assertTrue(block["dscb"]["nominal"]["limited"])
        self.assertIn("not regenerated samples", " ".join(self.result["limitations"]))
        self.assertTrue(FIGURE.exists())
