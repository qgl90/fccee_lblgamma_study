"""Focused checks of the boost, angle sign convention and PHSP density used by
signal_kinematics.py (run from this directory: python -m unittest
test_signal_kinematics)."""

import math
import unittest

import numpy as np

from signal_kinematics import (boost_to_rest, chain_observables, invariant2,
                               phsp_cdf)


class BoostConventions(unittest.TestCase):
    def test_parent_is_at_rest_in_its_own_frame(self):
        parent = np.array([6.0, 1.0, 2.0, 3.0])          # m^2 = 36 - 14 = 22
        rest = boost_to_rest(parent, parent)
        self.assertAlmostEqual(rest[0], math.sqrt(22.0), places=12)
        self.assertTrue(np.allclose(rest[1:], 0.0, atol=1e-12))

    def test_rest_frame_energies_sum_to_parent_mass(self):
        parent = np.array([7.0, 1.5, -2.0, 3.0])
        first = np.array([2.0, 0.4, 0.1, 1.2])
        second = np.array([1.5, 0.5, -0.4, 0.3])
        third = parent - first - second                    # exact four-momentum sum
        self.assertAlmostEqual(invariant2(third), 6.75, places=12)
        energies = [boost_to_rest(d, parent)[0] for d in (first, second, third)]
        self.assertAlmostEqual(sum(energies), math.sqrt(invariant2(parent)), places=10)

    def test_collinear_lepton_angle_convention(self):
        # B at rest (m = 5 GeV), photon and charged lepton along +z, neutrino -z:
        # the l-nu system flies along -z, so the lepton is at cos_theta_l = -1.
        b = np.array([5.0, 0.0, 0.0, 0.0])
        photon = np.array([1.5, 0.0, 0.0, 1.5])
        lepton = np.array([1.0, 0.0, 0.0, 1.0])
        neutrino = np.array([2.5, 0.0, 0.0, -2.5])
        obs = chain_observables(b, lepton, neutrino, photon)
        self.assertAlmostEqual(obs["q2"], 10.0, places=10)
        self.assertAlmostEqual(obs["egamma_star"], 1.5, places=10)
        self.assertAlmostEqual(obs["elepton_star"], 1.0, places=10)
        self.assertAlmostEqual(obs["cos_theta_l"], -1.0, places=10)
        self.assertAlmostEqual(obs["cos_theta_l_photonaxis"], 1.0, places=10)
        self.assertAlmostEqual(obs["cos_theta_gamma_lep"], 1.0, places=10)
        self.assertAlmostEqual(obs["m_lgamma"], 0.0, places=10)

    def test_helicity_is_invariant_under_a_transverse_lab_boost(self):
        photon = np.array([2., 0., 0., 2.])
        lepton = np.array([1.5, 1.5, 0., 0.])
        neutrino = np.array([1.5, -1.5, 0., 0.])
        b = photon + lepton + neutrino
        lab_frame = np.array([5., -4., 0., 0.])
        boosted = [boost_to_rest(p, lab_frame) for p in (b, lepton, neutrino, photon)]
        self.assertAlmostEqual(chain_observables(*boosted)['cos_theta_l'], 0., places=12)


class PhaseSpaceDensity(unittest.TestCase):
    def test_massless_fraction_above_threshold_closed_form(self):
        # dN/dE ~ E on [0, m/2] gives P(E > 1 GeV) = 1 - (2/m)^2.
        mass = 5.27926
        self.assertAlmostEqual(1.0 - phsp_cdf(1.0, mass, 0.0), 1.0 - 4.0 / mass**2, places=9)
        self.assertAlmostEqual(phsp_cdf(0.0, mass, 0.0), 0.0, places=12)
        self.assertAlmostEqual(phsp_cdf(mass / 2.0, mass, 0.0), 1.0, places=6)

    def test_lepton_mass_suppresses_the_endpoint(self):
        mass = 5.27926
        electron = float(phsp_cdf(1.0, mass, 0.00051099895))
        muon = float(phsp_cdf(1.0, mass, 0.1056583755))
        self.assertGreater(muon, electron)
        self.assertLess(muon - electron, 1e-3)


if __name__ == "__main__":
    unittest.main()
