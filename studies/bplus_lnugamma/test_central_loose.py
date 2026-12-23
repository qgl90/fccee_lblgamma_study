"""Unit tests for the central loose B+ -> l nu gamma pilot.

No file access: the reconstruction-level helpers, the ancestry labelling rules
and the cutflow/composition bookkeeping are tested on synthetic inputs.  The
real-file run is validated separately by the produced manifest.
"""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import central_loose as cl  # noqa: E402
from kinematics import (B_MASS, corrected_mass, massless_solutions,  # noqa: E402
                        rest_energy)

P_B_Z = 3.0
E_B = math.hypot(B_MASS, P_B_Z)


def _decay(invisible):
    """B travelling along +z decaying to a massless `invisible` + visible."""
    assert abs(invisible[0] - math.hypot(*invisible[1:])) < 1e-12
    return (E_B - invisible[0], -invisible[1], -invisible[2],
            P_B_Z - invisible[3])


class KinematicsReuse(unittest.TestCase):
    def test_corrected_mass_is_the_minimum_parent_mass(self):
        # The true parent is always an admissible solution, so the corrected
        # mass (minimum parent mass) can never exceed m(B).
        for invisible in ((0.8, 0.8, 0.0, 0.0), (0.5, -0.4, 0.3, 0.0),
                          (1.1, 0.6, -0.9, 0.2)):
            visible = _decay(invisible)
            m_vis2 = visible[0] ** 2 - sum(x * x for x in visible[1:])
            m_corr = corrected_mass(visible, (0., 0., 1.))
            self.assertGreaterEqual(m_corr, math.sqrt(max(m_vis2, 0.0)))
            self.assertLessEqual(m_corr, B_MASS)

    def test_corrected_mass_attains_the_parent_mass_at_the_margin(self):
        # A massless visible system with p_T = m_B/2 has exactly one massless
        # solution and m_corr = m_B: m_corr is the *minimum* parent mass.
        pt = B_MASS / 2.0
        long = 2.0
        visible = (math.hypot(pt, long), pt, 0.0, long)
        self.assertAlmostEqual(corrected_mass(visible, (0., 0., 1.)), B_MASS,
                               places=9)
        sols = massless_solutions(visible, (0., 0., 1.), B_MASS)
        self.assertEqual(len(sols), 1)
        self.assertAlmostEqual(math.hypot(*sols[0][1:]), 2.0 * long, places=9)

    def test_root_select_independence(self):
        """Both massless solutions are kept; no aggregation prefers one root."""
        visible = _decay((0.8, 0.8, 0.0, 0.0))
        sols = massless_solutions(visible, (0., 0., 1.), B_MASS)
        self.assertEqual(len(sols), 2)
        # the true parent is one of the two solutions
        self.assertAlmostEqual(
            min(abs(math.hypot(*s[1:]) - P_B_Z) for s in sols), 0.0, places=9)
        photon = (1.3, 0.2, -0.1, 1.1)
        egs = [rest_energy(photon, sol) for sol in sols]
        self.assertNotAlmostEqual(egs[0], egs[1])
        for perm in (sols, tuple(reversed(sols))):
            vals = [rest_energy(photon, sol) for sol in perm]
            self.assertAlmostEqual(max(vals), max(egs), places=12)
            self.assertAlmostEqual(min(vals), min(egs), places=12)
        threshold = 1.0
        self.assertEqual(len(sols) > 1 and min(egs) > threshold,
                         all(v > threshold for v in egs))
        self.assertEqual(max(egs) > threshold, any(v > threshold for v in egs))

    def test_boost_helper_agrees_with_rest_energy(self):
        visible = _decay((0.8, 0.8, 0.0, 0.0))
        photon = (1.3, 0.2, -0.1, 1.1)
        mass2 = photon[0] ** 2 - sum(x * x for x in photon[1:])
        for sol in massless_solutions(visible, (0., 0., 1.), B_MASS):
            v = cl.boosted_momenta(photon, sol)
            e_star = rest_energy(photon, sol)
            self.assertAlmostEqual(sum(x * x for x in v),
                                   e_star ** 2 - mass2, places=9)

    def test_rest_energy_of_a_photon_is_its_true_rest_frame_energy(self):
        # B -> gamma(+anything) at rest: E*_gamma = m_B / 2 for a two-body decay
        m_vis = B_MASS
        photon = (m_vis / 2.0, 0.0, 0.0, m_vis / 2.0)
        self.assertAlmostEqual(
            rest_energy(photon, (m_vis, 0.0, 0.0, 0.0)), m_vis / 2.0, places=9)


class Thrust(unittest.TestCase):
    def test_two_back_to_back_particles(self):
        value, axis = cl.thrust_axis([1., -1.], [0., 0.], [0., 0.])
        self.assertAlmostEqual(value, 1.0)
        self.assertAlmostEqual(abs(axis[0]), 1.0)

    def test_axis_follows_the_hardest_direction(self):
        value, axis = cl.thrust_axis([0., 0., 0.1, -0.1], [0., 0., 0.1, -0.1],
                                     [5., -1., 0.1, -0.1])
        self.assertGreater(value, 0.5)
        self.assertGreater(abs(axis[2]), 0.8)

    def test_single_particle_is_degenerate_not_a_crash(self):
        value, axis = cl.thrust_axis([0.], [0.], [3.])
        self.assertEqual(value, -1.0)  # FCCAnalyses returns -1 for n < 2
        self.assertAlmostEqual(abs(axis[2]), 1.0)


class TagVariants(unittest.TestCase):
    def test_same_opposite_either_both(self):
        self.assertEqual(cl.tag_variants(1, 0),
                         {"same": True, "opposite": False,
                          "either": True, "both": False})
        self.assertEqual(cl.tag_variants(0, 1),
                         {"same": False, "opposite": True,
                          "either": True, "both": False})
        self.assertEqual(cl.tag_variants(2, 3),
                         {"same": True, "opposite": True,
                          "either": True, "both": True})
        self.assertEqual(cl.tag_variants(0, 0),
                         {"same": False, "opposite": False,
                          "either": False, "both": False})


class Identifiers(unittest.TestCase):
    def test_heavy_hadron_digits(self):
        self.assertTrue(cl.is_b_hadron(521))
        self.assertTrue(cl.is_b_hadron(-511))
        self.assertTrue(cl.is_b_hadron(5122))
        self.assertTrue(cl.is_c_hadron(411))
        self.assertTrue(cl.is_c_hadron(4122))
        self.assertFalse(cl.is_b_hadron(411))
        self.assertFalse(cl.is_c_hadron(521))
        self.assertFalse(cl.is_b_hadron(22))
        self.assertTrue(cl.is_light_meson(211))
        self.assertTrue(cl.is_light_meson(321))
        self.assertFalse(cl.is_light_meson(411))
        self.assertFalse(cl.is_light_meson(11))

    def test_pair_class_priority(self):
        self.assertEqual(cl.pair_class(False, True, "b_hadron", "pi0", 1, 2, True, True),
                         "incomplete_ancestry")
        self.assertEqual(cl.pair_class(True, True, "fake_lepton", "pi0", 1, 2, True, True),
                         "fake_lepton")
        self.assertEqual(cl.pair_class(True, True, "b_hadron", "cluster_non_photon", 1, 2, True, True),
                         "photon_fake")
        self.assertEqual(cl.pair_class(True, True, "b_hadron", "b_direct", 4, 4, True, True),
                         "same_B_direct_photon")
        self.assertEqual(cl.pair_class(True, True, "b_hadron", "pi0", 4, 5, True, True),
                         "different_B")
        self.assertEqual(cl.pair_class(True, True, "b_hadron", "pi0", 4, None, True, True),
                         "b_lepton_bjet_fragment_photon")
        self.assertEqual(cl.pair_class(True, True, "b_hadron", "isr_beam", 4, None, True, False),
                         "b_lepton_isr_photon")
        self.assertEqual(cl.pair_class(True, True, "b_hadron", "pi0", 4, None, True, False),
                         "b_lepton_nonb_photon")


class Pi0PartnerVeto(unittest.TestCase):
    def test_either_photon_is_vetoed_independent_of_input_order(self):
        opening = 2*math.asin(cl.M_PI0/2)  # two 1 GeV photons at eta=0
        for order in ((0, 1, 2), (2, 1, 0), (1, 0, 2)):
            photons = [dict(index=k, e=1., eta=0., phi=0. if k==0 else opening,
                            hemi=1 if k<2 else -1) for k in order]
            cl._attach_pi0_partners(photons)
            vetoed = {p['index'] for p in photons if p['mgg_dist'] < .015}
            self.assertEqual(vetoed, {0, 1})

    def test_forward_two_photon_mass_crossing_phi_seam(self):
        eta = 1.8
        opening = 2*math.asin(cl.M_PI0 * math.cosh(eta)/2)
        photons = [dict(index=i, e=1., eta=eta, phi=phi, hemi=1)
                   for i, phi in enumerate((-math.pi+opening/2, math.pi-opening/2))]
        cl._attach_pi0_partners(photons)
        for p in photons:
            self.assertAlmostEqual(p['mgg'], cl.M_PI0, places=12)
            self.assertLess(p['mgg_dist'], .015)

    def test_eta_partner_threshold_is_applied_to_each_end(self):
        for partner_e, expected in ((.499, False), (.5, True), (.501, True)):
            angle = 2*math.asin(.548/(2*math.sqrt(partner_e*4.)))
            lead = dict(e=4., eta=0., phi=0., hemi=1)
            soft = dict(e=partner_e, eta=0., phi=angle, hemi=1)
            opposite = dict(e=partner_e, eta=0., phi=angle, hemi=0)
            cl._attach_pi0_partners([lead, soft, opposite])
            self.assertEqual(lead['eta_500'], expected)
            self.assertTrue(soft['eta_500'])
            self.assertFalse(opposite['eta_500'])
            self.assertFalse(lead['pi0_500'])


class Bookkeeping(unittest.TestCase):
    """Synthetic 4 events / 9 pairs with known standalone and nested counts."""

    PAIRS = {0: 3, 1: 2, 2: 2, 3: 2}
    CLASS = {0: "same_B_pi0", 1: "same_B_pi0",
             2: "different_B", 3: "different_B"}

    def _rows(self):
        ev = [{"event_entry": i, "n_rp": 10, "n_lep_loose": 1,
               "n_photon_loose": 1} for i in range(4)]
        cands = []
        for entry, count in self.PAIRS.items():
            for slot in range(count):
                row = {"event_entry": entry, "mc_pair_class": self.CLASS[entry],
                       "pass_all": 0}
                for _, field in cl.CAND_CUTS:
                    row[field] = 0
                row["pass_same_hemi"] = 1 if entry < 3 else 0
                row["pass_b_proxy"] = 1 if slot == 0 else 0
                row["pass_egstar"] = 1 if (entry < 2 and slot == 0) else 0
                row["pass_all"] = row["pass_same_hemi"] and row["pass_b_proxy"]
                cands.append(row)
        return ev, cands

    def test_event_cutflow_is_nested(self):
        ev, cands = self._rows()
        rows = cl._cutflow_event(ev, cands)
        for r in rows:
            if r["eff_conditional"] is not None:
                self.assertLessEqual(r["eff_conditional"], 1.0 + 1e-12)
        e3 = [r for r in rows if r["selection"].startswith("e3")][0]
        self.assertAlmostEqual(e3["eff_conditional"], 1.0)
        self.assertAlmostEqual(e3["eff_cumulative"], 1.0)

    def test_standalone_and_cumulative_counts_are_separate(self):
        ev, cands = self._rows()
        rows = cl._cutflow_event(ev, cands)
        c1 = [r for r in rows if "c1_same_hemisphere" in r["selection"]][0]
        c2 = [r for r in rows if "c2_b_hemisphere_proxy" in r["selection"]][0]
        # c1 alone: events 0-2; cumulative: same
        self.assertEqual(c1["n_pass_alone"], 3)
        self.assertEqual(c1["n_pass"], 3)
        # c2 alone: every event has a slot-0 pair; cumulative after c1: 3
        self.assertEqual(c2["n_pass_alone"], 4)
        self.assertEqual(c2["n_pass"], 3)
        self.assertAlmostEqual(c2["eff_cumulative"], 3 / 4)
        self.assertAlmostEqual(c2["eff_conditional"], 1.0)
        # the pair count carried by the cumulative c2 row is the nested set
        self.assertEqual(c2["n_pairs_after"], 3)

    def test_composition_event_and_pair_bases(self):
        ev, cands = self._rows()
        out = cl._composition(cands, "selected")
        rows = {(r["basis"], r["mc_pair_class"]): r for r in out}
        a = rows[("events", "same_B_pi0")]
        b = rows[("events", "different_B")]
        # 5 pairs in 2 events for class A, 4 pairs in 2 events for class B
        self.assertEqual(a["n_pairs"], 5)
        self.assertEqual(a["n_events"], 2)
        self.assertEqual(a["denominator_n"], 4)
        self.assertAlmostEqual(a["fraction"], 0.5)
        self.assertEqual(b["n_events"], 2)
        self.assertAlmostEqual(b["fraction"], 0.5)
        pa = rows[("pairs_descriptive", "same_B_pi0")]
        self.assertEqual(pa["n_pairs"], 5)
        self.assertEqual(pa["denominator_n"], 9)
        self.assertAlmostEqual(pa["fraction"], 5 / 9)

    def test_composition_event_denominator_counts_unique_events(self):
        # two pairs of the same class in one event: event fraction is 1/1
        ev, cands = self._rows()
        out = cl._composition([r for r in cands if r["event_entry"] == 0],
                              "selected")
        rows = {r["basis"]: r for r in out}
        self.assertEqual(rows["events"]["n_events"], 1)
        self.assertEqual(rows["events"]["denominator_n"], 1)
        self.assertAlmostEqual(rows["events"]["fraction"], 1.0)
        self.assertEqual(rows["pairs_descriptive"]["n_pairs"], 3)
        self.assertAlmostEqual(rows["pairs_descriptive"]["fraction"], 1.0)

    def test_wilson_interval(self):
        lo, hi = cl.wilson_interval(0, 10)
        self.assertGreaterEqual(lo, 0.0)
        self.assertLess(hi, 0.5)
        lo, hi = cl.wilson_interval(10, 10)
        self.assertGreater(lo, 0.5)
        self.assertLessEqual(hi, 1.0)
        lo1, hi1 = cl.wilson_interval(5, 10)
        lo2, hi2 = cl.wilson_interval(50, 100)
        self.assertLess(hi2 - lo2, hi1 - lo1)
        self.assertEqual(cl.wilson_interval(0, 0), (0.0, 1.0))


if __name__ == "__main__":
    unittest.main()
