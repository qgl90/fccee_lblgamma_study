#!/usr/bin/env python3
"""Focused closure tests for the E4 test-only signal validation."""

import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import gg_test_split_validation as e4  # noqa: E402
import train_mode_bdt as tm  # noqa: E402

ROOT = HERE.parents[1]
CANDS = Path("/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet")
KEYS = Path("/tmp/rquaglia@cern.ch/gg_sm_reach/v3_candidate_keys.parquet")
SCORES = Path("/tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg/scores_test.parquet")
FROZEN = ROOT / "docs/data/gg_sm_reach_20261210.json"
RESULT = ROOT / "docs/data/gg_test_split_validation_20261211.json"


class DSCBMetadata(unittest.TestCase):
    def test_gaussian_limit_tail_is_explicit_and_template_finite(self):
        shape = {"sigma": 0.025, "mu": 5.279, "n_fit": 10,
                 "alpha_l": 2., "n_l": 3., "alpha_r": np.inf, "n_r": 1.,
                 "converged": True, "initial_converged": True,
                 "restart_count": 0}
        info = e4._dscb_info(np.full(70, 1. / 70), shape)
        self.assertTrue(info["right_tail_gaussian_limit"])
        self.assertIsNone(info["alpha_r"])
        self.assertTrue(info["template_finite"])
        self.assertAlmostEqual(info["template_sum"], 1.)
        self.assertIsNone(info["dscb_restart_stable"])

    def test_bad_template_is_rejected(self):
        shape = {"sigma": 0.025, "mu": 5.279, "n_fit": 10,
                 "alpha_l": 2., "n_l": 3., "alpha_r": 2., "n_r": 3.,
                 "converged": True, "initial_converged": True,
                 "restart_count": 0}
        with self.assertRaisesRegex(ValueError, "invalid DSCB template"):
            e4._dscb_info(np.array([np.nan, 1.]), shape)
        with self.assertRaisesRegex(ValueError, "negative DSCB template"):
            e4._dscb_info(np.array([-0.1, 1.1]), shape)


@unittest.skipUnless(RESULT.exists(), "final E4 scan output is not available")
class FinalScan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = json.loads(RESULT.read_text())

    def test_all_design_cuts_are_finite_and_profile_converged(self):
        n = 0
        for design, d in self.result["designs"].items():
            for cut, row in d["cuts"].items():
                n += 1
                for sample in e4.SIGNALS:
                    info = row["info"][sample]
                    self.assertTrue(info["template_finite"], (design, cut))
                    self.assertAlmostEqual(info["template_sum"], 1.)
                    self.assertGreaterEqual(info["template_min"], 0.)
                    for key in ("eff", "sigma_mev", "mu_gev"):
                        self.assertTrue(np.isfinite(info[key]),
                                        (design, cut, sample, key))
                    self.assertEqual(
                        info["dscb_restart_count"],
                        0 if info["dscb_initial_converged"] else 1)
                for scenario in ("none", "pi0_0p2_eta_1p0"):
                    out = row[scenario]
                    for key in ("Z_B0", "Z_Bs", "ul_bf_B0"):
                        self.assertTrue(np.isfinite(out[key]),
                                        (design, cut, scenario, key))
                    for key in ("B0", "Bs"):
                        self.assertTrue(np.isfinite(out["rel_prec"][key]))
                        self.assertTrue(out["profile_converged"][key],
                                        (design, cut, scenario, key))
        self.assertEqual(n, 154)

    def test_optimizer_stability_flags_are_separate_from_physics(self):
        unstable = []
        for design, d in self.result["designs"].items():
            for cut, row in d["cuts"].items():
                for sample in e4.SIGNALS:
                    info = row["info"][sample]
                    if not info["dscb_initial_converged"]:
                        unstable.append((design, cut, sample))
                        # The frozen shape remains the estimator; the restart
                        # is only an NLL/stability diagnostic.
                        self.assertTrue(info["dscb_restart_stable"])
                        self.assertTrue(
                            np.isfinite(info["dscb_nll_improvement"]))
                        self.assertGreaterEqual(
                            info["dscb_nll_improvement"], -1.e-3)
        # Native-dtype fit: 45 initial cap hits, all diagnosed stable.
        self.assertEqual(len(unstable), 45)

    def test_native_fatal_shape_and_gaussian_limit_are_recorded(self):
        fatal = self.result["designs"]["nominal"]["cuts"]["0.9995"]
        b0 = fatal["info"]["bd2gammagamma"]
        self.assertFalse(b0["dscb_initial_converged"])
        self.assertAlmostEqual(b0["sigma_mev"], 124.46789772355962)
        self.assertAlmostEqual(b0["dscb_nll_improvement"],
                               1.4832807243510615)
        best = self.result["designs"]["best"]["cuts"]["0.995"]
        b0 = best["info"]["bd2gammagamma"]
        self.assertTrue(b0["right_tail_gaussian_limit"])
        self.assertIsNone(b0["alpha_r"])
        self.assertTrue(b0["template_finite"])
        self.assertAlmostEqual(b0["template_sum"], 1.)

    def test_stored_score_accounting(self):
        s = self.result["split"]["stored_score"]
        self.assertEqual(s["stored_signal_rows"], 42248)
        self.assertEqual(s["matched_stored_score_rows"], 42229)
        self.assertEqual(s["stored_signal_rows_absent_from_frozen"], 19)
        self.assertAlmostEqual(s["stored_signal_absent_score_min"],
                               0.004559534136205912)
        self.assertAlmostEqual(s["stored_signal_absent_score_max"],
                               0.04847946763038635)
        self.assertLessEqual(s["stored_signal_absent_score_max"], 0.05)

    def test_idealised_best_is_only_five_sigma_design(self):
        for design, d in self.result["designs"].items():
            z = d["frozen_working_point_comparison"]["test_only"]["Z_B0"]
            self.assertEqual(z >= 5., design == "best")


class KeyMap(unittest.TestCase):
    def test_filtered_candidate_slot_is_taken_from_keys_not_cumcount(self):
        # Event 7 has two candidates in v3; the low-score first candidate is
        # absent from the filtered frozen cache. Its cached row must retain
        # key-side candidate_slot=1, not compressed cumcount() slot=0.
        keys = pd.DataFrame({
            "sample": ["bd2gammagamma"] * 3,
            "file": ["chunk_0.root"] * 3,
            "event": [7, 7, 8],
            "candidate_slot": [0, 1, 0],
            "event_entry": [1, 1, 2],
            "input_entry": [1, 1, 2],
            "gg_mass": [5.1, 5.2, 5.3],
            "truth": [1, 1, 0],
        })
        cands = pd.DataFrame({
            "kind": ["signal", "signal"],
            "sample": ["bd2gammagamma", "bd2gammagamma"],
            "file": ["chunk_0.root", "chunk_0.root"],
            "event": [7, 8],
            "mass_nominal": [5.2, 5.3],
            "truth": [1, 0],
            "score": [0.9, 0.8],
        })
        scores = pd.DataFrame({
            "sample": ["bd2gammagamma"] * 3,
            "file": ["chunk_0.root"] * 3,
            "event_entry": [1, 2, 99],
            "candidate_slot": [1, 0, 0],
            "label": [1, 1, 1],
            "score": [0.900001, 0.8, 0.04],
        })
        m = e4.exact_join(cands, keys, scores)
        self.assertEqual(len(m), 2)
        self.assertEqual(m.loc[0, "candidate_slot"], 1)
        self.assertEqual(m.loc[0, "event_entry"], 1)
        self.assertEqual(m.loc[0, "stored_join"], "both")
        self.assertAlmostEqual(m.loc[0, "stored_score"], 0.900001)
        self.assertEqual(
            m.loc[0, "split"],
            tm.split_code(["bd2gammagamma"], ["chunk_0.root"], [1])[0])
        # Event 99 has no frozen/key partner: below-filter absence is allowed.
        self.assertEqual(m.attrs["stored_signal_rows_absent_from_frozen"], 1)
        self.assertAlmostEqual(m.attrs["stored_signal_absent_score_min"], 0.04)
        self.assertAlmostEqual(m.attrs["stored_signal_absent_score_max"], 0.04)
        closure = e4.score_closure(m)
        self.assertEqual(closure["matched_stored_score_rows"], 2)
        self.assertLessEqual(closure["max_abs_diff"], 1.1e-6)

    def test_absent_stored_row_above_frozen_filter_is_rejected(self):
        keys = pd.DataFrame({
            "sample": ["bd2gammagamma"],
            "file": ["chunk_0.root"], "event": [7],
            "candidate_slot": [0], "event_entry": [1],
            "input_entry": [1], "gg_mass": [5.2], "truth": [1],
        })
        cands = pd.DataFrame({
            "kind": ["signal"], "sample": ["bd2gammagamma"],
            "file": ["chunk_0.root"], "event": [7],
            "mass_nominal": [5.2], "truth": [1], "score": [0.9],
        })
        scores = pd.DataFrame({
            "sample": ["bd2gammagamma"] * 2,
            "file": ["chunk_0.root"] * 2,
            "event_entry": [1, 99], "candidate_slot": [0, 0],
            "label": [1, 1], "score": [0.9, 0.04],
        })
        m = e4.exact_join(cands, keys, scores)
        self.assertEqual(m.attrs["stored_signal_rows_absent_from_frozen"], 1)
        scores.loc[1, "score"] = 0.050001
        with self.assertRaisesRegex(ValueError, "above frozen 0.05 filter"):
            e4.exact_join(cands, keys, scores)

    def test_signal_template_preserves_native_float32_input(self):
        rng = np.random.default_rng(42)
        raw = rng.normal(5.28, 0.035, 3000).astype(np.float32)
        edges = np.linspace(5.0, 5.55, 71)
        seen = {}
        original = e4.frozen.dscb_template

        def record_dtype(m, e):
            seen["dtype"] = np.asarray(m).dtype
            return original(m, e)

        e4.frozen.dscb_template = record_dtype
        try:
            tpl, shape = e4.signal_template(raw, edges)
        finally:
            e4.frozen.dscb_template = original
        expected, expected_shape = original(raw, edges)
        self.assertEqual(seen["dtype"], np.dtype(np.float32))
        self.assertTrue(np.array_equal(tpl, expected))
        for key, value in expected_shape.items():
            self.assertEqual(shape[key], value)

    def test_all_design_veto_factors_reproduce_frozen_yield_ratios(self):
        frozen = json.loads(FROZEN.read_text())
        self.assertEqual(len(frozen["designs"]), 11)
        for design, d in frozen["designs"].items():
            cut = str(d["best_cut_B0"])
            row = d["cuts"][cut]
            b0_keep, bs_keep, zbb_keep = e4.veto_factors(design)
            measured = dict(zip(("bd2gammagamma", "bs2gammagamma", "zbb"),
                                (b0_keep, bs_keep, zbb_keep)))
            for source, key in (("bd2gammagamma", "B0"),
                                ("bs2gammagamma", "Bs"),
                                ("zbb", "zbb")):
                expected = (row["pi0_0p2_eta_1p0"]["yields"][key]
                            / row["none"]["yields"][key])
                self.assertAlmostEqual(measured[source], expected, places=12,
                                       msg=f"{design} {source}")
            # The peaking B0 -> pi0pi0 yield is deliberately unscaled.
            self.assertEqual(row["pi0_0p2_eta_1p0"]["yields"]["pi0pi0"],
                             row["none"]["yields"]["pi0pi0"])

    def test_generated_denominator_includes_events_without_candidates(self):
        meta = {"generated": {
            "bd2gammagamma/chunk_0.root": 17,
            "bs2gammagamma/chunk_0.root": 19,
            "bd2pi0pi0/chunk_0.root": 23,
        }}
        got = e4.generated_splits(meta)
        for sample in e4.SIGNALS + (e4.PEAK,):
            n = meta["generated"][f"{sample}/chunk_0.root"]
            self.assertEqual(got[sample]["generated"], n)
            self.assertEqual(
                sum(got[sample][s] for s in e4.SPLIT_NAMES), n)
            direct = tm.split_code([sample] * n, ["chunk_0.root"] * n,
                                   np.arange(n))
            self.assertEqual(got[sample]["test"], int(np.sum(direct == 2)))
        self.assertEqual(got["bd2gammagamma"]["test"],
                         tm.split_code(["bd2gammagamma"] * 17,
                                       ["chunk_0.root"] * 17,
                                       np.arange(17)).tolist().count(2))

    def test_unique_event_efficiency_is_not_candidate_row_efficiency(self):
        m = pd.DataFrame({
            "sample": ["bd2gammagamma"] * 4 + ["bs2gammagamma"],
            "file": ["chunk_0.root"] * 5,
            "event": [1, 1, 2, 3, 4],
            "event_entry": [10, 10, 20, 30, 40],
            "truth": [1, 1, 1, 0, 1],
            "score": [0.99999] * 5,
            "mass_best": [5.2, 5.21, 5.22, 5.23, 5.3],
            "split": [2, 2, 2, 2, 2],
        })
        table = e4.signal_table(
            m, "best", 0.9999,
            {"bd2gammagamma": 100, "bs2gammagamma": 50}, split=e4.TEST)
        self.assertEqual(table["bd2gammagamma"]["candidate_rows"], 3)
        self.assertEqual(table["bd2gammagamma"]["unique_events"], 2)
        self.assertEqual(table["bd2gammagamma"]["efficiency"], 0.02)
        self.assertEqual(table["bs2gammagamma"]["unique_events"], 1)
        self.assertEqual(table["bs2gammagamma"]["efficiency"], 0.02)


@unittest.skipUnless(CANDS.exists() and KEYS.exists() and SCORES.exists()
                     and FROZEN.exists(),
                     "frozen E4 temporary inputs are not available")
class FrozenClosure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.keys = pd.read_parquet(KEYS)
        cls.meta = json.loads(Path(str(KEYS) + ".meta.json").read_text())
        cls.m = e4.exact_join(pd.read_parquet(CANDS), cls.keys,
                              pd.read_parquet(SCORES))
        cls.generated_detail = e4.generated_splits(cls.meta)
        cls.generated_all = {
            s: cls.generated_detail[s]["generated"] for s in e4.SIGNALS}
        cls.generated_test = {
            s: cls.generated_detail[s]["test"] for s in e4.SIGNALS}
        cls.frozen_doc, cls.fixed = e4.fixed_inputs(FROZEN)

    def test_exact_v3_join_and_stored_score_closure(self):
        self.assertEqual(len(self.m), 214601)
        self.assertTrue((self.m.key_join == "both").all())
        self.assertTrue(np.array_equal(self.m.truth, self.m.truth_key))
        closure = e4.score_closure(self.m)
        self.assertEqual(closure["matched_stored_score_rows"], 42229)
        self.assertEqual(closure["frozen_cache_rows_without_stored_score"],
                         172372)
        self.assertLess(closure["max_abs_diff"], 1.e-5)
        self.assertFalse(any(closure["discordant_at_cuts"].values()))

    def test_exact_generated_test_denominators(self):
        expected = {"bd2gammagamma": 25023, "bs2gammagamma": 25002,
                    "bd2pi0pi0": 25020}
        for sample, n in expected.items():
            self.assertEqual(self.generated_detail[sample]["test"], n)
            self.assertEqual(self.generated_detail[sample]["generated"],
                             100000)

    def test_frozen_best_closure_and_test_only_finite_result(self):
        closure = e4.closure_checks(
            self.m, self.frozen_doc, self.fixed, self.generated_all, "best")
        self.assertTrue(closure["efficiency_match"])
        self.assertAlmostEqual(closure["efficiencies"]["bd2gammagamma"],
                               0.45311)
        self.assertAlmostEqual(closure["efficiencies"]["bs2gammagamma"],
                               0.44974)
        frozen = self.frozen_doc["designs"]["best"]["cuts"]["0.9999"]
        self.assertAlmostEqual(closure["Z_B0"]["pi0_0p2_eta_1p0"],
                               frozen["pi0_0p2_eta_1p0"]["Z_B0"],
                               places=5)
        row, info = e4.evaluate(
            self.m, self.frozen_doc, self.fixed, "best", 0.9999,
            self.generated_test, split=e4.TEST)
        for sample in e4.SIGNALS:
            self.assertEqual(info[sample]["n_fit"] > 0, True)
            self.assertTrue(np.isfinite(info[sample]["sigma_mev"]))
        for scenario in ("none", "pi0_0p2_eta_1p0"):
            self.assertTrue(np.isfinite(row[scenario]["Z_B0"]))
            self.assertTrue(np.isfinite(row[scenario]["Z_Bs"]))
            self.assertGreater(row[scenario]["yields"]["B0"], 0)


if __name__ == "__main__":
    unittest.main()
