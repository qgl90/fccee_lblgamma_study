#!/usr/bin/env python3
"""Focused checks for the paired charged-channel ECAL scan."""

import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from calorimeter_resolution_scan import (  # noqa: E402
    WINDOWS, neutral_scan, observables, smear)
from kinematics import corrected_mass, rest_energy  # noqa: E402

ZERO = {'stochastic': 0.0, 'constant': 0.0, 'electronics': 0.0,
        'angular': -1.0, 'merge_mode': 'none'}


class Observables(unittest.TestCase):
    def test_matches_scalar_corrected_mass_and_rest_energy(self):
        photon = np.array([2.0, 1.0, 0.0, 0.0])
        lepton = np.array([1.0, -0.5, 0.5, 0.0])
        b = np.array([5.27934, 0.0, 0.0, 0.0])
        axis = np.array([0.0, 0.0, 1.0])
        mcorr, egstar = observables(photon[None], lepton[None], b[None], axis[None])
        self.assertAlmostEqual(float(mcorr[0]), corrected_mass(photon + lepton, axis), places=12)
        self.assertAlmostEqual(float(egstar[0]), rest_energy(photon, b), places=12)

    def test_broadcast_toy_axis(self):
        photon = np.array([[[2.0, 1.0, 0.0, 0.0]]])
        lepton = np.array([[1.0, -0.5, 0.5, 0.0]])
        b = np.array([[5.27934, 0.0, 0.0, 0.0]])
        axis = np.array([[0.0, 0.0, 1.0]])
        mcorr, egstar = observables(photon, lepton, b, axis)
        self.assertEqual(mcorr.shape, (1, 1))
        self.assertEqual(egstar.shape, (1, 1))


class Smearing(unittest.TestCase):
    def test_zero_response_is_identity(self):
        momentum = np.array([0.1, -0.2, 4.9])
        photon = np.concatenate([[np.linalg.norm(momentum)], momentum])[None]
        result = smear(photon, ZERO, np.random.default_rng(7), 5)
        self.assertEqual(result.shape, (5, 1, 4))
        self.assertTrue(np.allclose(result, photon[None]))

    def test_nominal_response_preserves_mean_energy_and_direction(self):
        momentum = np.array([0.1, -0.2, 4.9])
        photon = np.concatenate([[np.linalg.norm(momentum)], momentum])[None]
        result = smear(photon, {'stochastic': 0.03, 'constant': 0.0, 'electronics': 0.0,
                                'angular': 0.0, 'angular_a': 1.0, 'angular_b': 0.0,
                                'angular_c': 0.0, 'merge_mode': 'distance'}, np.random.default_rng(8), 20000)
        self.assertEqual(result.shape, (20000, 1, 4))
        self.assertAlmostEqual(float(result[:, 0, 0].mean()), photon[0, 0], delta=0.01 * photon[0, 0])
        norms = np.linalg.norm(result[:, 0, 1:], axis=1)
        self.assertTrue(np.allclose(norms, result[:, 0, 0], rtol=1e-12))


class NeutralWindow(unittest.TestCase):
    def test_zero_response_keeps_truth_pi0_inside(self):
        energy = 0.06795
        pair = np.array([[[energy, 0.0, 0.0, energy],
                          [energy, 0.0, 0.0, -energy]]])
        result = neutral_scan(pair, ZERO, WINDOWS['pi0'], np.random.default_rng(9), 5)
        self.assertEqual(result['pairs'], 1)
        self.assertAlmostEqual(result['truth_window_fraction'], 1.0)
        self.assertAlmostEqual(result['window_fraction_truth_inside'], 1.0)
        self.assertAlmostEqual(result['mass_gev']['median'], 2 * energy, places=12)


if __name__ == '__main__':
    unittest.main()
