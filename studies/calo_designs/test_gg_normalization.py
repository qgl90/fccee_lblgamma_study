#!/usr/bin/env python3
"""Closure tests for gg_normalization.py (run with unittest or pytest)."""

import json
import math
import unittest
from pathlib import Path

import numpy as np

from gg_normalization import (
    acceptance_efficiency,
    acceptance_integral,
    branching_from_production_time,
    build_scenarios,
    convert_branching,
    decay_shape,
    efficiency_model_bias,
    exponential_acceptance_integral,
    full_time_integral,
    mixing_factor,
    mixing_uncertainty,
    mixing_y,
    observed_branching,
    production_time_branching,
    production_yield,
    propagate_y_uncertainty,
    step_acceptance_integral,
    weighted_asymmetry,
)

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config" / "gg_b0_bs_theory_20261211.json"


class MixingFactors(unittest.TestCase):
    def test_zero_mixing_is_one(self):
        for convention in ("production_time",
                           "tagged_coherent_time_integrated",
                           "untagged_time_integrated"):
            for asymmetry in (-1.0, -0.3, 0.0, 0.7, 1.0):
                self.assertAlmostEqual(
                    mixing_factor(convention, 0.0, asymmetry), 1.0, places=15)

    def test_untagged_sign_and_tagged_independence(self):
        y = 0.05931818181818181
        plus = mixing_factor("untagged_time_integrated", y, 1.0)
        minus = mixing_factor("untagged_time_integrated", y, -1.0)
        tagged = mixing_factor("tagged_coherent_time_integrated", y)
        self.assertAlmostEqual(plus, 1.063058709833293, places=14)
        self.assertAlmostEqual(minus, 0.9440034327397554, places=14)
        self.assertAlmostEqual(tagged, 1.0035310712865242, places=14)
        self.assertGreater(plus, tagged)
        self.assertLess(minus, tagged)
        self.assertAlmostEqual(
            mixing_factor("untagged_time_integrated", y, 0.0), tagged, places=15)

    def test_full_time_integral_matches_factor(self):
        for y in (0.0, 0.0025, 0.0645):
            for a in (-1.0, -0.2, 0.0, 0.4, 1.0):
                self.assertAlmostEqual(
                    full_time_integral(y, a),
                    mixing_factor("untagged_time_integrated", y, a),
                    places=14)

    def test_tagged_to_production_round_trip(self):
        for y_source, y_target in ((0.0645, 0.05931818181818181),
                                   (0.0023, 0.0025), (0.0, 0.0)):
            for a in (-1.0, 0.19374, 1.0):
                tagged = 2.964e-7
                production = production_time_branching(
                    tagged, "tagged_coherent_time_integrated", y_source, a)
                returned = branching_from_production_time(
                    production, "tagged_coherent_time_integrated", y_target, a)
                expected = tagged * (1.0 - y_source ** 2) / (
                    1.0 - y_target ** 2)
                self.assertAlmostEqual(returned, expected, delta=1.e-21)
                back = convert_branching(
                    returned, "tagged_coherent_time_integrated",
                    "tagged_coherent_time_integrated", y_target, y_source, a)
                self.assertAlmostEqual(back, tagged, delta=1.e-21)

    def test_tagged_value_does_not_get_another_full_correction(self):
        config = json.loads(CONFIG.read_text())
        result = build_scenarios(config)
        self.assertTrue(result["frozen_closure"]["passes"])
        for meson in ("B0", "Bs"):
            fraction = result["branching_fractions"][meson]
            self.assertEqual(fraction["tagged_reference"]["value"],
                             config["sm_branching_fractions"][meson]
                             ["tagged_time_integrated"]["value"])
            self.assertAlmostEqual(
                fraction["ratios_to_tagged_reference"]["tagged_current"],
                ((1.0 - fraction["reference_y"] ** 2) /
                 (1.0 - result["current_mixing"][meson]["y"] ** 2)),
                places=14)

    def test_physical_bounds_and_invalid_inputs(self):
        with self.assertRaises(ValueError):
            mixing_y(0.0, 0.1)
        with self.assertRaises(ValueError):
            mixing_y(0.66, 1.4)
        with self.assertRaises(ValueError):
            mixing_factor("untagged_time_integrated", 0.06, 1.01)
        with self.assertRaises(ValueError):
            mixing_factor("not_a_convention", 0.06)
        with self.assertRaises(ValueError):
            acceptance_efficiency(0.06, 0.0, -1.0)
        with self.assertRaises(ValueError):
            exponential_acceptance_integral(0.06, 0.0, -1.0)
        with self.assertRaises(ValueError):
            weighted_asymmetry(0.4, 0.2, 0.4, 0.2)
        with self.assertRaises(ValueError):
            production_yield(6.e12, -0.15, 0.4, 1.e-8)


class AcceptanceIntegrals(unittest.TestCase):
    def test_constant_acceptance(self):
        for y in (0.0, 0.0025, 0.05931818181818181, 0.0645):
            for a in (-1.0, 0.19374, 1.0):
                self.assertAlmostEqual(
                    acceptance_efficiency(y, a, 0.37), 0.37, places=14)
                self.assertAlmostEqual(
                    acceptance_efficiency(y, a, 1.0), 1.0, places=14)

    def test_zero_acceptance_is_zero(self):
        self.assertEqual(acceptance_integral(0.0645, 0.3, 0.0), 0.0)
        self.assertEqual(acceptance_efficiency(0.0645, 0.3, 0.0), 0.0)
        self.assertEqual(
            observed_branching(2.964e-7, 0.0645, 0.3, epsilon=0.0), 0.0)

    def test_step_acceptance_against_split_numeric_integral(self):
        for y in (0.0, 0.0025, 0.0645):
            for a in (-1.0, 0.0, 0.3, 1.0):
                for x0 in (0.0, 0.2, 1.0, 3.0):
                    exact = step_acceptance_integral(y, a, x0)
                    # Shift x=x0+u and apply Gauss-Laguerre to u>=0.
                    # The discontinuity at x0 is outside the quadrature.
                    x, w = np.polynomial.laguerre.laggauss(128)
                    shifted = np.cosh(y * (x + x0)) + a * np.sinh(
                        y * (x + x0))
                    numeric = math.exp(-x0) * np.dot(w, shifted)
                    self.assertAlmostEqual(numeric, exact, places=11)
                    self.assertGreaterEqual(exact, 0.0)
                    self.assertLessEqual(exact,
                                         full_time_integral(y, a) + 1.e-14)
                    self.assertAlmostEqual(
                        step_acceptance_integral(y, a, 0.0),
                        full_time_integral(y, a), places=14)

    def test_exponential_acceptance_against_quadrature(self):
        for y in (0.0, 0.0025, 0.05931818181818181):
            for a in (-1.0, 0.19374, 1.0):
                for slope in (0.0, 0.05, 0.5, 2.0):
                    exact = exponential_acceptance_integral(y, a, slope)
                    numeric = acceptance_integral(
                        y, a, lambda x, slope=slope: np.exp(-slope * x))
                    self.assertAlmostEqual(numeric, exact, places=11)

    def test_proper_time_density_normalizes_to_untagged_factor(self):
        for y in (0.0, 0.0025, 0.0645):
            for a in (-1.0, 0.0, 0.3, 1.0):
                x, w = np.polynomial.laguerre.laggauss(128)
                integral = np.dot(w, np.cosh(y * x) + a * np.sinh(y * x))
                self.assertAlmostEqual(
                    integral, full_time_integral(y, a), places=11)

    def test_efficiency_bias_closes_for_same_model(self):
        y = 0.0645
        epsilon = lambda x: 1.0 - np.exp(-x / 0.4)
        for a in (-1.0, 0.0, 0.3, 1.0):
            self.assertAlmostEqual(
                efficiency_model_bias(y, a, a, epsilon), 1.0, places=13)
        biased = efficiency_model_bias(y, 0.2779, -1.0, epsilon)
        self.assertNotAlmostEqual(biased, 1.0, places=3)
        self.assertGreater(biased, 0.0)

    def test_observed_branching_is_b_th_times_integral(self):
        y, a, epsilon = 0.0645, 0.3, 0.42
        value = observed_branching(2.964e-7, y, a, epsilon)
        expected = (2.964e-7 * epsilon *
                    mixing_factor("untagged_time_integrated", y, a))
        self.assertAlmostEqual(value, expected, places=21)


class UncertaintyAndScenarios(unittest.TestCase):
    def test_correlated_y_uncertainty(self):
        y, sigma = propagate_y_uncertainty(
            0.6600, 0.0024, 0.0783, 0.0035, correlation=-0.09)
        self.assertAlmostEqual(y, 0.05931818181818181, places=15)
        self.assertAlmostEqual(sigma, 0.0026795538936361923, places=13)
        independent = math.sqrt((0.0035 / (2.0 * 0.6600)) ** 2 +
                                (0.0783 * 0.0024 /
                                 (2.0 * 0.6600 ** 2)) ** 2)
        self.assertGreater(sigma, independent)
        with self.assertRaises(ValueError):
            propagate_y_uncertainty(0.66, 0.0024, 0.0783, 0.0035, 1.1)

    def test_weighted_asymmetry_sm_values(self):
        self.assertAlmostEqual(
            weighted_asymmetry(0.386, -0.979, 0.614, 0.931),
            0.19374, places=14)
        self.assertAlmostEqual(
            weighted_asymmetry(0.361, -0.9999507, 0.639, 0.9998180),
            0.2779014993, places=12)

    def test_frozen_and_sourced_production(self):
        config = json.loads(CONFIG.read_text())
        result = build_scenarios(config)
        frozen = result["production_scenarios"]["frozen_20261210"]
        sourced = result["production_scenarios"]["sourced_2026"]
        self.assertEqual(frozen["N_B0"], 7.2e11)
        self.assertEqual(frozen["N_Bs"], 1.8e11)
        self.assertAlmostEqual(sourced["N_B0"], 7.402752e11, places=3)
        self.assertAlmostEqual(sourced["N_Bs"], 1.8144e11, places=3)
        self.assertAlmostEqual(
            frozen["expected_decays"]["B0"]["tagged_reference"],
            9734.4, places=8)
        self.assertAlmostEqual(
            frozen["expected_decays"]["Bs"]["tagged_reference"],
            53352.0, places=8)

    def test_bs_untagged_minus_one_scenario_is_not_the_sm_prediction(self):
        config = json.loads(CONFIG.read_text())
        result = build_scenarios(config)
        fraction = result["branching_fractions"]["Bs"]
        a_sm = fraction["polarization_weighted_A_DeltaGamma"]
        self.assertGreater(a_sm, 0.0)
        y = result["current_mixing"]["Bs"]["y"]
        b_th = fraction["production_time"]["value"]
        f_plus = mixing_factor("untagged_time_integrated", y, 1.0)
        f_minus = mixing_factor("untagged_time_integrated", y, -1.0)
        f_sm = mixing_factor("untagged_time_integrated", y, a_sm)
        self.assertLess(f_minus, f_sm)
        self.assertLess(f_sm, f_plus)
        self.assertAlmostEqual(
            f_minus, mixing_factor("untagged_time_integrated", y, -1.0),
            places=14)
        self.assertGreater(b_th, 0.0)

    def test_mixing_uncertainty_zero_for_zero_sigma_or_production(self):
        self.assertEqual(
            mixing_uncertainty(1.e-8, "production_time", 0.06, 0.003), 0.0)
        for convention in ("tagged_coherent_time_integrated",
                           "untagged_time_integrated"):
            self.assertEqual(
                mixing_uncertainty(1.e-8, convention, 0.06, 0.0), 0.0)
            self.assertGreater(
                mixing_uncertainty(1.e-8, convention, 0.06, 0.003, 0.2), 0.0)

    def test_output_is_json_serializable(self):
        result = build_scenarios(json.loads(CONFIG.read_text()))
        json.dumps(result)


if __name__ == "__main__":
    unittest.main()