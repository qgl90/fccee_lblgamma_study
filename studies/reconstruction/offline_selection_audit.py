#!/usr/bin/env python3
"""Audit diphoton vetoes after nominal candidate preselection.

Every input candidate remains in the output with reconstructed-only cut flags.
Truth and ancestry are read solely for diagnostic category counts. The input
may contain the saved same-hemisphere selected-photon pair lists from
study_diphoton_veto.py, raw type-22 pair lists from nominal reconstruction,
or both. These are distinct scenarios.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


MASSES = {"pi0": 0.1349768, "eta": 0.547862}
PAIRS = {
    "selected_same_hemisphere": "same_hemisphere_diphoton_masses_gev",
    "all_raw_type22": "gamma_combo_other_gamma_mass",
}
IDENTITY = ("source_id", "event_entry", "candidate_slot", "candidates_in_event")


def values(table, name):
    return np.asarray(table[name].to_numpy(zero_copy_only=False))


def eta_match(table):
    p = values(table, "proton_mc_parent_index")
    grandparent = values(table, "proton_mc_grandparent_index")
    return ((p >= 0) & (p == values(table, "pion_mc_parent_index")) &
            (np.abs(values(table, "proton_mc_parent_pdg")) == 3122) &
            (values(table, "mass_hypothesis_correct") == 1) &
            (np.abs(values(table, "photon_mc_parent_pdg")) == 221) &
            (grandparent >= 0) &
            (grandparent == values(table, "photon_mc_grandparent_index")) &
            (np.abs(values(table, "proton_mc_grandparent_pdg")) == 5122))


def categories(table, sample):
    matched = values(table, "truth_matched") == 1
    if sample in ("signal_phsp", "signal_physics"):
        return np.where(matched, "direct_signal", "wrong_signal_combination")
    if sample == "lbgamma_eta":
        return np.where(eta_match(table), "eta_feeddown", "wrong_eta_combination")
    return np.where(matched, "direct_signal_in_zbb", "inclusive_zbb_other")


def pair_flags(pair_lists, pi0_half_window_mev, eta_half_window_mev):
    n = len(pair_lists)
    has_partner = np.zeros(n, dtype=bool)
    min_pi0 = np.full(n, np.nan, dtype=np.float32)
    min_eta = np.full(n, np.nan, dtype=np.float32)
    for i, pairs in enumerate(pair_lists):
        valid = np.asarray([m for m in pairs or [] if m is not None and np.isfinite(m)],
                           dtype=float)
        if valid.size:
            has_partner[i] = True
            min_pi0[i] = np.min(np.abs(valid - MASSES["pi0"]))
            min_eta[i] = np.min(np.abs(valid - MASSES["eta"]))
    pi0_pass = ~has_partner | (min_pi0 > pi0_half_window_mev / 1000.)
    eta_pass = ~has_partner | (min_eta > eta_half_window_mev / 1000.)
    return has_partner, min_pi0, min_eta, pi0_pass, eta_pass


def counts(mask, category, source, event):
    selected = np.flatnonzero(mask)
    return {
        "candidates": int(len(selected)),
        "candidate_bearing_events": int(len({(int(source[i]), int(event[i]))
                                             for i in selected})),
        "by_category": {
            str(name): {
                "candidates": int(sum(category[i] == name for i in selected)),
                "candidate_bearing_events": int(len({(int(source[i]), int(event[i]))
                    for i in selected if category[i] == name})),
            }
            for name in sorted(set(category))
        },
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--sample", choices=("signal_phsp", "signal_physics",
                                         "lbgamma_eta", "zbb"), required=True)
    ap.add_argument("--output-prefix", type=Path, required=True)
    ap.add_argument("--max-events", type=int, default=1000,
                    help="Maximum candidate-bearing output events (default: 1000); "
                         "use 0 only for an established full production comparison")
    ap.add_argument("--pi0-half-window-mev", type=float, default=20.)
    ap.add_argument("--eta-half-window-mev", type=float, default=50.)
    ap.add_argument("--iso-r03-nolambda-max", type=float,
                    help="Optional exploratory upper cut on daughter-removed R=0.3 photon isolation")
    ap.add_argument("--lambda-d0-abs-sig-min", type=float,
                    help="Optional exploratory lower cut on absolute fitted Lambda d0 significance")
    args = ap.parse_args()
    if args.max_events < 0 or args.pi0_half_window_mev < 0 or args.eta_half_window_mev < 0:
        ap.error("Event cap and veto half-windows must be nonnegative")
    if ((args.iso_r03_nolambda_max is not None and args.iso_r03_nolambda_max < 0) or
            (args.lambda_d0_abs_sig_min is not None and args.lambda_d0_abs_sig_min < 0)):
        ap.error("Optional isolation/displacement thresholds must be nonnegative")
    table = pq.read_table(args.input)
    missing = [name for name in (*IDENTITY, "truth_matched")
               if name not in table.column_names]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")
    if not any(column in table.column_names for column in PAIRS.values()):
        raise ValueError("Input has no supported diphoton pair-list column")
    if args.max_events:
        source = values(table, "source_id")
        event = values(table, "event_entry")
        groups = list(dict.fromkeys(zip(source.tolist(), event.tolist())))
        keep = set(groups[:args.max_events])
        table = table.filter(pa.array([pair in keep for pair in zip(source, event)]))
    source = values(table, "source_id")
    event = values(table, "event_entry")
    slot = values(table, "candidate_slot")
    keys = list(zip(source.tolist(), event.tolist(), slot.tolist()))
    if len(set(keys)) != len(keys):
        raise ValueError("Duplicate (source_id, event_entry, candidate_slot) keys")
    category = categories(table, args.sample)
    table = table.append_column("offline_truth_category", pa.array(category))
    baseline = np.ones(table.num_rows, dtype=bool)
    extra_cuts = []
    if args.iso_r03_nolambda_max is not None:
        isolation = values(table, "iso_R03_noLambda").astype(float)
        passed = (np.isfinite(isolation) & (isolation >= 0) &
                  (isolation <= args.iso_r03_nolambda_max))
        table = table.append_column("offline_pass_iso_r03_nolambda", pa.array(passed))
        extra_cuts.append(("isolation", passed))
    if args.lambda_d0_abs_sig_min is not None:
        displacement = values(table, "lambda_d0_sig").astype(float)
        passed = (np.isfinite(displacement) & (displacement > -998) &
                  (np.abs(displacement) >= args.lambda_d0_abs_sig_min))
        table = table.append_column("offline_pass_lambda_d0_abs_sig", pa.array(passed))
        extra_cuts.append(("lambda_d0", passed))
    report = {
        "input": str(args.input), "sample": args.sample,
        "max_candidate_bearing_output_events": args.max_events or None,
        "veto_half_window_mev": {"pi0": args.pi0_half_window_mev,
                                  "eta": args.eta_half_window_mev},
        "optional_thresholds": {
            "iso_R03_noLambda_max": args.iso_r03_nolambda_max,
            "abs_lambda_d0_sig_min": args.lambda_d0_abs_sig_min},
        "denominator": "all candidate rows in this diagnostic input; distinct output events use (source_id,event_entry)",
        "baseline": counts(baseline, category, source, event),
        "scenarios": {},
    }
    for label, column in PAIRS.items():
        if column not in table.column_names:
            report.setdefault("unavailable_scenarios", {})[label] = (
                f"input lacks {column}")
            continue
        pairs = table[column].to_pylist()
        has, d_pi0, d_eta, p_pi0, p_eta = pair_flags(
            pairs, args.pi0_half_window_mev, args.eta_half_window_mev)
        for name, data in (("has_partner", has), ("nearest_pi0_gev", d_pi0),
                           ("nearest_eta_gev", d_eta), ("pass_pi0", p_pi0),
                           ("pass_eta", p_eta), ("pass_pi0_eta", p_pi0 & p_eta)):
            table = table.append_column(f"offline_{label}_{name}", pa.array(data))
        stages = [("baseline", baseline), ("pi0", p_pi0),
                  ("pi0_then_eta", p_pi0 & p_eta)]
        joint = p_pi0 & p_eta
        for name, passed in extra_cuts:
            joint = joint & passed
            stages.append((stages[-1][0] + "_then_" + name, joint))
        scenario = {"partner_candidates": int(has.sum()), "stages": {}}
        previous = baseline
        for stage, mask in stages:
            entry = counts(mask, category, source, event)
            entry["conditional_candidate_retention"] = (
                entry["candidates"] / int(previous.sum()) if previous.sum() else None)
            entry["cumulative_candidate_retention"] = (
                entry["candidates"] / table.num_rows if table.num_rows else None)
            previous_events = counts(previous, category, source, event)[
                "candidate_bearing_events"]
            baseline_events = report["baseline"]["candidate_bearing_events"]
            entry["conditional_event_retention"] = (
                entry["candidate_bearing_events"] / previous_events
                if previous_events else None)
            entry["cumulative_event_retention"] = (
                entry["candidate_bearing_events"] / baseline_events
                if baseline_events else None)
            for name, class_counts in entry["by_category"].items():
                prev_total = int(np.count_nonzero(previous & (category == name)))
                base_total = report["baseline"]["by_category"][name]["candidates"]
                prev_events = counts(previous, category, source, event)[
                    "by_category"][name]["candidate_bearing_events"]
                base_events = report["baseline"]["by_category"][name][
                    "candidate_bearing_events"]
                class_counts["conditional_candidate_retention"] = (
                    class_counts["candidates"] / prev_total if prev_total else None)
                class_counts["cumulative_candidate_retention"] = (
                    class_counts["candidates"] / base_total if base_total else None)
                class_counts["conditional_event_retention"] = (
                    class_counts["candidate_bearing_events"] / prev_events
                    if prev_events else None)
                class_counts["cumulative_event_retention"] = (
                    class_counts["candidate_bearing_events"] / base_events
                    if base_events else None)
            scenario["stages"][stage] = entry
            previous = mask
        scenario["eta_alone"] = counts(p_eta, category, source, event)
        report["scenarios"][label] = scenario
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    output = args.output_prefix.with_suffix(".parquet")
    summary = args.output_prefix.with_suffix(".json")
    pq.write_table(table, output, compression="zstd")
    report["output"] = str(output)
    summary.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"sample": args.sample, "rows": table.num_rows,
                      "events": report["baseline"]["candidate_bearing_events"],
                      "summary": str(summary)}, indent=2))


if __name__ == "__main__":
    main()
