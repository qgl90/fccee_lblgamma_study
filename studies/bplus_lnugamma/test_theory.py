#!/usr/bin/env python3
"""Tests for studies/bplus_lnugamma/theory.py.

Run from this directory:
    python3 -m pytest test_theory.py -q
    python3 -m unittest test_theory -v

The published-reference tests use numbers transcribed from
arXiv:1804.04962 (B18) and arXiv:1110.3228 (BR11):
  * Delta xi from B18 Fig. 4, digitised from the vector figure
    (plots/Deltaxi.pdf in the arXiv e-print).  The curve is identical in the
    three panels because Delta xi does not depend on lambda_B.  Digitisation
    uncertainty is about 2e-4 absolute, hence the 1e-3 tolerance.
  * F_A - F_V = BR11 Eq. (2.14), a closed-form identity the module claims to
    satisfy exactly with xi switched off.
  * alpha_s(1.5 GeV) = 0.348929 and Lambda_QCD^(4) = 0.291552 GeV, B18
    Table 1.
  * B18 Sec. 5 states the higher-twist correction is negative and of order
    10-30% of the leading power for E_gamma ~ 2 GeV.
"""

import math
import unittest

import numpy as np

import theory as t


# B18 Fig. 4 digitised reference (defined once in theory.py).
B18_FIG4_DELTA_XI = t.PUBLISHED_DELTA_XI_FIG4


class KinematicsTest(unittest.TestCase):

    def setUp(self):
        self.inputs = t.Inputs()

    def test_phase_space_mask_and_bounds(self):
        # E_l in [m_B/2 - E_gamma, m_B/2]; x_l in [1-x_gamma, 1].
        m_b = self.inputs.m_B
        eg = np.array([1.0, 1.7, 2.4])
        lo, hi = t.lepton_energy_bounds(eg, self.inputs)
        np.testing.assert_allclose(lo, 0.5 * m_b - eg, atol=1e-12)
        np.testing.assert_allclose(hi, 0.5 * m_b, atol=1e-12)
        el = np.array([float(lo[0]), 0.5 * (lo[1] + hi[1]), float(hi[2])])
        self.assertTrue(np.all(t.phase_space_mask(eg, el, self.inputs)))
        # Boundary points are kept; points 1 MeV outside are not.
        edge = np.concatenate([lo, hi])
        edges_eg = np.concatenate([eg, eg])
        self.assertTrue(np.all(t.phase_space_mask(edges_eg, edge,
                                                 self.inputs)))
        bad = np.concatenate([lo - 1e-3, hi + 1e-3])
        self.assertFalse(np.any(t.phase_space_mask(edges_eg, bad,
                                                   self.inputs)))

    def test_lepton_bounds_are_cos_theta_plus_minus_one(self):
        eg = np.array([1.0, 1.5, 2.0, 2.5])
        lo, hi = t.lepton_energy_bounds(eg, self.inputs)
        np.testing.assert_allclose(
            t.lepton_energy_from_cos(eg, -1.0, self.inputs), lo, atol=1e-12)
        np.testing.assert_allclose(
            t.lepton_energy_from_cos(eg, 1.0, self.inputs), hi, atol=1e-12)

    def test_cos_theta_roundtrip(self):
        eg = np.linspace(1.0, 2.5, 7)
        cos = np.linspace(-0.9, 0.9, 7)
        el = t.lepton_energy_from_cos(eg, cos, self.inputs)
        np.testing.assert_allclose(
            t.cos_theta_lepton(eg, el, self.inputs), cos, atol=1e-12)

    def test_q2_and_missing_mass_ranges(self):
        m_b = self.inputs.m_B
        self.assertAlmostEqual(float(t.q2(0.0, self.inputs)), m_b**2)
        self.assertAlmostEqual(float(t.q2(m_b / 2, self.inputs)), 0.0,
                               places=9)
        # m^2(l gamma) = m_B^2 - 2 m_B E_nu spans [0, 2 m_B E_g].
        eg = 2.0
        lo, hi = t.lepton_energy_bounds(eg, self.inputs)
        m2 = [float(t.m2_lepton_gamma(eg, e, self.inputs)) for e in (lo, hi)]
        self.assertAlmostEqual(m2[0], 0.0, places=8)
        self.assertAlmostEqual(m2[1], 2.0 * m_b * eg, places=8)


class DalitzNormalisationTest(unittest.TestCase):

    def setUp(self):
        self.inputs = t.Inputs()

    def test_lepton_integral_reproduces_single_differential(self):
        for eg in (1.1, 1.5, 2.0, 2.4):
            lo, hi = t.lepton_energy_bounds(eg, self.inputs)
            el = np.linspace(float(lo), float(hi), 20001)
            integ = np.trapezoid(
                t.dalitz_density_e(eg, el, self.inputs), el)
            single = float(t.differential_width_dE(eg, self.inputs))
            self.assertLess(abs(integ / single - 1.0), 1e-7,
                            msg=f"E_gamma={eg}")

    def test_cos_integral_reproduces_single_differential(self):
        for eg in (1.1, 1.7, 2.2):
            cos = np.linspace(-1.0, 1.0, 20001)
            integ = np.trapezoid(
                t.dalitz_density_cos(eg, cos, self.inputs), cos)
            single = float(t.differential_width_dE(eg, self.inputs))
            self.assertLess(abs(integ / single - 1.0), 1e-7)

    def _dalitz_integral(self, e_min, **kwargs):
        # Dalitz triangle: x_g in [x_c,1], x_l in [1-x_g,1].  Substitute
        # x_g = x_c + (1-x_c)s, x_l = 1 - x_g v, s,v in [0,1];
        # Jacobian (1-x_c) x_g.
        x, w = np.polynomial.legendre.leggauss(120)
        xc = 2.0 * e_min / self.inputs.m_B
        s = 0.5 * (x + 1.0)
        ws = 0.5 * w
        xg = xc + (1.0 - xc) * s
        wg = (1.0 - xc) * ws
        xg2, v2 = np.meshgrid(xg, s, indexing="ij")
        w2 = np.outer(wg, ws)
        xl = 1.0 - xg2 * v2
        dens = t.dalitz_density_x(xg2, xl, self.inputs, **kwargs)
        return np.sum(w2 * xg2 * dens)

    def test_full_dalitz_integral_reproduces_leading_power_total(self):
        total = self._dalitz_integral(0.0, power_corrections=False)
        closed = t.leading_power_total_width(self.inputs)
        self.assertLess(abs(total / closed - 1.0), 1e-9)

    def test_partial_dalitz_integral_reproduces_partial_width(self):
        for e_min in (1.0, 1.5):
            total = self._dalitz_integral(e_min)
            quad = t.partial_width(e_min, None, self.inputs)
            self.assertLess(abs(total / quad - 1.0), 1e-6,
                            msg=f"E_min={e_min}")

    def test_total_with_power_corrections_is_refused(self):
        # dxi ~ 1/E_gamma^2 makes the end-point integral divergent.
        with self.assertRaises(ValueError):
            t.partial_width(0.0, None, self.inputs)
        with self.assertRaises(ValueError):
            t.total_branching(self.inputs, power_corrections=True)
        self.assertGreater(t.total_branching(self.inputs), 0.0)

    def test_mask_zeroes_unphysical_points(self):
        # At E_gamma=1 GeV the allowed E_l window is [1.64, 2.64] GeV.
        self.assertEqual(float(t.dalitz_density_e(1.0, 3.2, self.inputs)), 0.0)
        self.assertEqual(float(t.dalitz_density_e(1.0, 1.0, self.inputs)), 0.0)
        self.assertEqual(float(t.dalitz_density_x(0.9, 1.5, self.inputs)), 0.0)
        self.assertEqual(float(t.dalitz_density_x(0.9, 0.05, self.inputs)), 0.0)
        self.assertGreater(float(t.dalitz_density_e(1.0, 2.0, self.inputs)), 0)
        # mask=False keeps the algebraic continuation of the same formula.
        self.assertNotEqual(
            float(t.dalitz_density_e(1.0, 3.2, self.inputs, mask=False)), 0.0)


class AbsoluteRateTest(unittest.TestCase):

    def setUp(self):
        self.inputs = t.Inputs()

    def test_partial_width_matches_closed_form_leading_power(self):
        for e_min in (0.0, 1.0, 1.5, 2.0):
            w = t.partial_width(e_min, None, self.inputs,
                                power_corrections=False)
            closed = (t.leading_power_total_width(self.inputs)
                      * t.leading_power_fraction(e_min, self.inputs))
            self.assertLess(abs(w / closed - 1.0), 1e-9)

    def test_partial_fraction_closed_form(self):
        # fraction = 1 - 3x_c^2 + 2x_c^3 (integrand ~ x(1-x)).
        for e_min in (0.5, 1.0, 1.8):
            xc = 2.0 * e_min / self.inputs.m_B
            expected = 1.0 - 3.0 * xc**2 + 2.0 * xc**3
            self.assertAlmostEqual(
                t.leading_power_fraction(e_min, self.inputs), expected,
                places=15)
        self.assertAlmostEqual(
            t.leading_power_fraction(0.0, self.inputs), 1.0, places=15)
        self.assertAlmostEqual(
            t.leading_power_fraction(0.5 * self.inputs.m_B, self.inputs),
            0.0, places=15)

    def test_rate_scales_as_inverse_lambda_b_squared(self):
        base = t.leading_power_total_width(self.inputs)
        other = t.Inputs(lambda_B=0.70)
        self.assertLess(
            abs(t.leading_power_total_width(other) / base - 0.25), 1e-12)

    def test_leading_power_matches_hand_formula(self):
        i = self.inputs
        gamma = (i.alpha_em * i.G_F**2 * i.V_ub**2 * i.e_u**2 * i.f_B**2
                 * i.m_B**5 / (288.0 * math.pi**2 * i.lambda_B**2))
        self.assertLess(
            abs(t.leading_power_total_width(i) / gamma - 1.0), 1e-12)

    def test_branching_fraction_magnitude(self):
        br = t.leading_power_total_branching(self.inputs)
        self.assertGreater(br, 1e-6)
        self.assertLess(br, 1e-5)
        self.assertLess(abs(br * t.HBAR_GEV_S / self.inputs.tau_B
                            / t.leading_power_total_width(self.inputs) - 1.0),
                        1e-12)


class RadiativeFactorTest(unittest.TestCase):

    def setUp(self):
        self.inputs = t.PAPER_INPUTS
        self.eg = np.array([1.05, 1.35, 1.5, 2.0, 2.35, 2.6])

    def test_vector_matches_scalar(self):
        vec = t.radiative_factor(self.eg, self.inputs)
        sca = np.array([float(t.radiative_factor(float(e), self.inputs))
                        for e in self.eg])
        np.testing.assert_allclose(vec, sca, rtol=1e-14, atol=0.0)
        dvec = t.differential_width_dE(self.eg, self.inputs, radiative="nll")
        dsca = np.array([float(t.differential_width_dE(float(e), self.inputs,
                                                       radiative="nll"))
                         for e in self.eg])
        np.testing.assert_allclose(dvec, dsca, rtol=1e-14, atol=0.0)

    def test_vector_dalitz_matches_scalar(self):
        el = np.array([0.9, 1.05, 1.2, 1.5, 1.65, 1.7])
        vec = t.dalitz_density_e(self.eg, el, self.inputs, radiative="nll")
        sca = np.array([float(t.dalitz_density_e(float(a), float(b),
                                                 self.inputs,
                                                 radiative="nll"))
                        for a, b in zip(self.eg, el)])
        np.testing.assert_allclose(vec, sca, rtol=1e-14, atol=0.0)

    def test_zero_coupling_limit_is_one(self):
        r = t.radiative_factor(self.eg, self.inputs, alpha_s_mu=0.0,
                               alpha_s_muh=0.0)
        np.testing.assert_allclose(r, 1.0, rtol=0.0, atol=0.0)

    def test_reduction_is_twenty_to_thirty_percent(self):
        eg = np.array([1.5, 2.0, 2.3])
        r = t.radiative_factor(eg, self.inputs)
        self.assertTrue(np.all(r > 0.6))
        self.assertTrue(np.all(r < 1.0))
        # B18/BR11 quote a 20-25% reduction near 2 GeV.
        self.assertGreater(float(r[1]), 0.68)
        self.assertLess(float(r[1]), 0.88)

    def test_scale_stability(self):
        # R * lambda_B(mu)/lambda_B(mu0) should be nearly mu-independent.
        vals = []
        for mu in (1.0, 1.5, 2.0):
            r = float(t.radiative_factor(2.0, self.inputs, mu=mu))
            lam = t.lambda_b_at_mu(self.inputs, mu)
            vals.append(r * lam / self.inputs.lambda_B)
        vals = np.array(vals)
        self.assertLess(np.max(np.abs(vals / vals.mean() - 1.0)), 0.06)

    def test_alpha_s_matches_published_table(self):
        self.assertAlmostEqual(
            float(t.alpha_s_3loop(1.5, 0.291552)), 0.348929, places=6)

    def test_lambda_b_evolution_switch(self):
        # LP ~ 1/lambda_B, so evolving lambda_B(mu) rescales the tree LP by
        # lambda_B(mu_0)/lambda_B(mu).
        base = t.Inputs()
        evolved = t.Inputs(evolve_lambda_b=True)
        ratio = (float(t.leading_power_form_factor(2.0, evolved))
                 / float(t.leading_power_form_factor(2.0, base)))
        expected = base.lambda_B / t.lambda_b_at_mu(base)
        self.assertAlmostEqual(ratio, expected, places=12)
        self.assertGreater(ratio, 1.0)

    def test_nll_undefined_at_zero_energy(self):
        with self.assertRaises(ValueError):
            t.radiative_factor(0.0, self.inputs)
        with self.assertRaises(ValueError):
            t.partial_width(0.0, None, self.inputs, radiative="nll")


class SymmetryBreakingTest(unittest.TestCase):

    def setUp(self):
        self.inputs = t.PAPER_INPUTS

    def test_delta_xi_matches_b18_eq_2_9(self):
        # B18 Eq. (2.9): Delta xi = e_b f_B m_B/(2 E m_b)
        #                            + e_u f_B m_B/(2 E)^2, with e_b=-1/3.
        i = self.inputs
        for eg in (1.2, 1.5, 2.0, 2.5):
            expected = (-i.f_B * i.m_B / (3.0 * 2.0 * eg * i.m_b)
                        + i.e_u * i.f_B * i.m_B / (2.0 * eg) ** 2)
            self.assertLess(
                abs(t.delta_xi(eg, i) / expected - 1.0), 1e-14)
            # BR11 Eq. (2.14): F_A(folded) - F_V
            #   = (f_B/E)[e_l - e_b m_B/m_b - e_u m_B/(2E)].
            identity = (i.f_B / eg) * (
                i.e_l - i.e_b * i.m_B / i.m_b
                - i.e_u * i.m_B / (2.0 * eg))
            self.assertLess(
                abs(t.axial_minus_vector(eg, i) / identity - 1.0), 1e-14)
            fv, fa = t.form_factors(eg, i)
            self.assertAlmostEqual(float(fv - fa), -float(identity),
                                   places=15)
            # B18 Eqs. (2.7)-(2.8): F_V - LP = +Delta xi, F_A^unfolded - LP
            # = -Delta xi.
            lp = float(t.leading_power_form_factor(eg, i))
            self.assertAlmostEqual(float(fv) - lp, float(expected), places=15)
            self.assertAlmostEqual(
                float(fa) - lp, -float(expected) - i.f_B / eg, places=15)

    def test_delta_xi_matches_b18_fig_4(self):
        for eg, ref in B18_FIG4_DELTA_XI.items():
            val = float(t.delta_xi(eg, self.inputs))
            self.assertLess(abs(val - ref), 1e-3,
                            msg=f"E_gamma={eg}: {val} vs digitised {ref}")

    def test_delta_xi_is_lambda_b_independent(self):
        a = t.Inputs()
        b = t.Inputs(lambda_B=0.25)
        for eg in (1.5, 2.0, 2.6):
            self.assertAlmostEqual(float(t.delta_xi(eg, a) / t.delta_xi(eg, b)),
                                   1.0, places=15)

    def test_power_corrections_lower_the_rate(self):
        i = self.inputs
        lp = t.partial_branching(1.0, inputs=i, power_corrections=False)
        full = t.partial_branching(1.0, inputs=i)
        self.assertLess(full, lp)


class HardCollinearTest(unittest.TestCase):

    def setUp(self):
        self.inputs = t.PAPER_INPUTS

    def test_integral_form_equals_closed_form(self):
        eg = np.linspace(1.05, 2.6, 40)
        np.testing.assert_allclose(
            t.xi_hard_collinear(eg, self.inputs),
            t.xi_hard_collinear_closed(eg, self.inputs),
            rtol=0.0, atol=1e-15)

    def test_size_and_sign_at_two_gev(self):
        # B18 Sec. 5: the higher-twist correction is negative and 10-30% of LP.
        lp = float(t.leading_power_form_factor(2.0, self.inputs))
        x = float(t.xi_hard_collinear(2.0, self.inputs))
        self.assertLess(x, 0.0)
        self.assertGreater(-x / lp, 0.10)
        self.assertLess(-x / lp, 0.30)

    def test_one_over_e_squared_scaling(self):
        # The 1/E^2 term dominates at large E; ratio(2,4) -> 4.
        a = float(t.xi_hard_collinear(2.0, self.inputs))
        b = float(t.xi_hard_collinear(4.0, self.inputs))
        self.assertGreater(a / b, 3.5)

    def test_switch_changes_the_rate(self):
        i = self.inputs
        off = t.partial_branching(1.0, inputs=i)
        on = t.partial_branching(1.0, inputs=i, xi_ht=True)
        self.assertLess(on, off)
        scan = t.partial_branching(1.0, inputs=i,
                                  xi_ht=t.HigherTwist(0.05, 0.10))
        self.assertGreater(scan, on)

    def test_additive_xi_parameter(self):
        i = self.inputs
        fv0, fa0 = t.form_factors(2.0, i)
        fv1, fa1 = t.form_factors(2.0, i, xi=0.02)
        self.assertAlmostEqual(float(fv1 - fv0), 0.02, places=15)
        self.assertAlmostEqual(float(fa1 - fa0), 0.02, places=15)


if __name__ == "__main__":
    unittest.main(verbosity=2)
