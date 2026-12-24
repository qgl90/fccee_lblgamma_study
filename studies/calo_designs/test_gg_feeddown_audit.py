#!/usr/bin/env python3
"""Focused tests for the E2 mass-only feed-down audit."""

import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import gg_feeddown_audit as e2  # noqa: E402

ROOT = HERE.parents[1]
PILOT = ROOT / "outputs/studies/b2gammagamma_v5_calo_pilot/stage1"
REFERENCE = ROOT / "config/radiative_bf_reference.json"
SCENARIOS = ROOT / "docs/data/gg_normalization_scenarios_20261211.json"
RESULT = ROOT / "docs/data/gg_feeddown_pilot_20261211.json"


class AcceptanceMath(unittest.TestCase):
    def test_unique_events_not_candidate_rows_are_the_numerator(self):
        arrays = {
            "event_entry": np.array([3, 3, 3, 4, 8], dtype=np.uint64),
            "gg_mass": np.array([5.2, 5.3, 3.0, 5.4, 7.0]),
            "gg_mass_calo_idea_delphes": np.array([5.2, 5.3, 3.0, 4.5, 5.5]),
            "gg_truth_matched": np.array([0, 0, 0, 0, 0], dtype=np.int32),
            "gg_photon1_parent_pdg": np.array([111, 111, 111, 111, 111]),
            "gg_photon2_parent_pdg": np.array([111, 111, 111, 111, 111]),
            "gg_photon1_matched": np.ones(5, dtype=np.int32),
            "gg_photon2_matched": np.ones(5, dtype=np.int32),
        }
        out = e2.measure_arrays(arrays, 10)
        nominal = out["mass_acceptance"]["nominal"]["regions"]["fit"]
        self.assertEqual(nominal["candidate_rows"], 3)
        self.assertEqual(nominal["accepted_events"], 2)
        self.assertEqual(nominal["efficiency"], 0.2)
        self.assertEqual(out["candidate_rows"], 5)
        self.assertEqual(out["candidate_tree_entries"], 3)
        self.assertEqual(
            out["truth_matched_mass_acceptance"]["nominal"]["regions"]["fit"]["accepted_events"],
            0)
        self.assertEqual(nominal["truth_topology_candidate_rows"]["parent_pi0_pi0"], 3)
        # Strict fit boundaries: 4.6 and 6.0 are excluded.
        self.assertEqual(
            out["mass_acceptance"]["idea_delphes"]["regions"]["fit"]["accepted_events"],
            2)
        self.assertEqual(
            out["mass_acceptance"]["idea_delphes"]["regions"]["low_sideband"]["accepted_events"],
            1)
        self.assertEqual(
            out["mass_acceptance"]["idea_delphes"]["regions"]["high_sideband"]["accepted_events"],
            0)

    def test_binomial_wilson_interval_contains_efficiency(self):
        out = e2.binomial_errors(211, 1000)
        self.assertAlmostEqual(out["efficiency"], 0.211)
        self.assertAlmostEqual(out["mc_stat_standard_error"],
                               math.sqrt(0.211 * 0.789 / 1000))
        self.assertLess(out["wilson_68"]["lower"], 0.211)
        self.assertGreater(out["wilson_68"]["upper"], 0.211)
        with self.assertRaises(ValueError):
            e2.binomial_errors(1001, 1000)

    def test_feeddown_uses_all_candidates_not_b_parent_truth_label(self):
        arrays = {
            "event_entry": np.array([1, 2], dtype=np.uint64),
            "gg_truth_matched": np.zeros(2, dtype=np.int32),
            "gg_photon1_parent_pdg": np.array([111, 221]),
            "gg_photon2_parent_pdg": np.array([111, 221]),
            "gg_photon1_matched": np.ones(2, dtype=np.int32),
            "gg_photon2_matched": np.ones(2, dtype=np.int32),
        }
        out = e2.measure_arrays(arrays, 2)
        self.assertEqual(out["truth"]["gg_truth_matched"], 0)
        self.assertEqual(out["truth"]["parent_pi0_pi0"], 1)
        self.assertEqual(out["truth"]["parent_eta_eta"], 1)


class BranchingNormalization(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = json.loads(REFERENCE.read_text())

    def test_forced_pseudoscalar_branching_is_applied_once(self):
        pi0 = e2.branching_input(self.reference, "bd2pi0pi0")
        self.assertEqual(pi0["kind"], "measurement")
        self.assertAlmostEqual(
            pi0["B_effective"], 1.46e-6 * 0.98823 ** 2)
        self.assertNotAlmostEqual(pi0["B_effective"], 1.46e-6, places=10)
        mixed = e2.branching_input(self.reference, "bd2pi0eta")
        self.assertAlmostEqual(
            mixed["B_effective"], 4.1e-7 * 0.98823 * 0.3936)

    def test_limit_modes_never_become_central_measurements(self):
        for mode in ("bs2pi0pi0", "bs2pi0eta", "bd2etaeta", "bs2etaeta"):
            entry = e2.branching_input(self.reference, mode)
            self.assertEqual(entry["kind"], "upper_limit_90cl")
            self.assertNotIn("B_effective", entry)
            self.assertIn("B_effective_limit_90cl", entry)
        eta = e2.branching_input(self.reference, "bd2etaeta")
        self.assertAlmostEqual(eta["B_effective_limit_90cl"],
                               1.0e-6 * 0.3936 ** 2)

    def test_frozen_parent_yield_closure(self):
        out = e2.production_yields(self.reference, None)
        self.assertEqual(out["frozen_20261210"]["N_B0"], 7.2e11)
        self.assertEqual(out["frozen_20261210"]["N_Bs"], 1.8e11)


@unittest.skipUnless(PILOT.exists(), "E2 pilot tuples are not available")
class PilotInputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = json.loads(REFERENCE.read_text())
        cls.measurements = {
            mode: e2.read_sample(PILOT / mode / "chunk_0.root")
            for mode in e2.MODES
        }

    def test_every_mode_has_1000_generated_and_all_seven_masses(self):
        self.assertEqual(len(self.measurements), 8)
        for mode, measured in self.measurements.items():
            self.assertEqual(measured["generated"], 1000, mode)
            self.assertEqual(measured["missing_mass_branches"], [], mode)
            self.assertEqual(len(measured["mass_acceptance"]), 7, mode)

    def test_signal_truth_match_is_not_feeddown_acceptance(self):
        for mode, info in e2.MODES.items():
            measured = self.measurements[mode]
            nominal = measured["mass_acceptance"]["nominal"]["regions"]["fit"]
            matched = measured["truth_matched_mass_acceptance"]["nominal"]["regions"]["fit"]
            if info["role"] == "signal":
                self.assertGreater(matched["accepted_events"], 0, mode)
                self.assertLessEqual(matched["accepted_events"],
                                     nominal["accepted_events"], mode)
            else:
                self.assertEqual(measured["truth"]["gg_truth_matched"], 0, mode)
                self.assertEqual(matched["accepted_events"], 0, mode)
                self.assertGreater(nominal["accepted_events"], 0, mode)
                top = nominal["truth_topology_candidate_rows"]
                self.assertGreater(top["both_photons_truth_matched"], 0, mode)

    def test_normalization_separates_measurements_and_limits(self):
        scenarios = json.loads(SCENARIOS.read_text())
        productions = e2.production_yields(self.reference, scenarios)
        branching, yields = e2.normalized_yields(
            self.reference, productions, self.measurements)
        self.assertEqual(set(branching), {
            "bd2pi0pi0", "bs2pi0pi0", "bd2pi0eta", "bs2pi0eta",
            "bd2etaeta", "bs2etaeta"})
        measured = yields["frozen_20261210"]["bd2pi0pi0"]["designs"]["nominal"]
        self.assertIn("expected_yield", measured)
        self.assertNotIn("expected_yield_90cl_upper", measured)
        limited = yields["frozen_20261210"]["bs2pi0eta"]["designs"]["nominal"]
        self.assertIn("expected_yield_90cl_upper", limited)
        self.assertNotIn("expected_yield", limited)


@unittest.skipUnless(RESULT.exists(), "E2 pilot output is not available")
class FinalPilotOutput(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = json.loads(RESULT.read_text())

    def test_output_declares_no_bdt_or_veto(self):
        definitions = self.result["definitions"]
        self.assertIsNone(definitions["bdt_cut"])
        self.assertIsNone(definitions["veto_scenario"])
        self.assertEqual(len(definitions["missing_design_masses"]), 4)
        self.assertIn("not_a_likelihood_input", self.result["status"])

    def test_nominal_acceptance_and_truth_counts(self):
        expected = {
            "bd2gammagamma": (868, 941, 859, 853),
            "bs2gammagamma": (860, 954, 855, 839),
            "bd2pi0pi0": (475, 538, 211, 0),
            "bs2pi0pi0": (524, 605, 241, 0),
            "bd2pi0eta": (432, 503, 157, 0),
            "bs2pi0eta": (447, 521, 186, 0),
            "bd2etaeta": (392, 469, 137, 0),
            "bs2etaeta": (440, 530, 156, 0),
        }
        for mode, (events, rows, fit, matched) in expected.items():
            measured = self.result["measurements"][mode]
            self.assertEqual(measured["candidate_tree_entries"], events, mode)
            self.assertEqual(measured["candidate_rows"], rows, mode)
            fit_row = measured["mass_acceptance"]["nominal"]["regions"]["fit"]
            self.assertEqual(fit_row["accepted_events"], fit, mode)
            self.assertAlmostEqual(fit_row["efficiency"], fit / 1000, mode)
            self.assertEqual(
                measured["truth_matched_mass_acceptance"]["nominal"]
                ["regions"]["fit"]["accepted_events"], matched, mode)

    def test_pi0pi0_mass_only_yield_is_not_frozen_selected_yield(self):
        measured = self.result["normalized_mass_only_yields"]["frozen_20261210"]["bd2pi0pi0"]["designs"]["nominal"]
        self.assertAlmostEqual(measured["expected_yield"], 216612.6797125253)
        self.assertGreater(measured["expected_yield"], 8705.571203612391)


if __name__ == "__main__":
    unittest.main()