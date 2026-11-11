#!/usr/bin/env python3
"""Check new stage-1 photon-pair lists and unchanged candidate building."""

import argparse
import json

import awkward as ak
import numpy as np
import uproot


PAIRS = ("gamma_combo_other_gamma_mass", "gamma_combo_other_gamma_index",
         "gamma_combo_same_hemi_all_mass", "gamma_combo_same_hemi_all_index",
         "gamma_combo_same_hemi_selected_mass", "gamma_combo_same_hemi_selected_index")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trial", required=True)
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--max-input-events", type=int, default=1000)
    args = ap.parse_args()
    with uproot.open(args.trial) as root:
        trial = root["events"]
        branches = ["event_entry", "n_lb", "lb_mass", "dm_gg_pi0"] + list(PAIRS)
        data = trial.arrays(branches, library="ak", how=dict)
    events = ak.to_list(data["event_entry"])
    counts = {"output_events": len(events), "candidates": 0,
              "all_raw_pairs": 0, "same_hemi_all_pairs": 0,
              "same_hemi_selected_pairs": 0}
    for i, entry in enumerate(events):
        n = int(data["n_lb"][i])
        assert n == len(data["lb_mass"][i]), (entry, "n_lb mismatch")
        for branch in PAIRS:
            assert len(data[branch][i]) == n, (entry, branch, "candidate axis mismatch")
        counts["candidates"] += n
        for slot in range(n):
            raw_m = ak.to_list(data["gamma_combo_other_gamma_mass"][i][slot])
            raw_idx = ak.to_list(data["gamma_combo_other_gamma_index"][i][slot])
            same_m = ak.to_list(data["gamma_combo_same_hemi_all_mass"][i][slot])
            same_idx = ak.to_list(data["gamma_combo_same_hemi_all_index"][i][slot])
            sel_m = ak.to_list(data["gamma_combo_same_hemi_selected_mass"][i][slot])
            sel_idx = ak.to_list(data["gamma_combo_same_hemi_selected_index"][i][slot])
            assert len(raw_m) == len(raw_idx)
            assert len(same_m) == len(same_idx)
            assert len(sel_m) == len(sel_idx)
            raw = dict(zip(raw_idx, raw_m))
            same = dict(zip(same_idx, same_m))
            assert all(j in raw and np.isclose(raw[j], m) for j, m in same.items())
            assert all(j in same and np.isclose(same[j], m) for j, m in zip(sel_idx, sel_m))
            if sel_m:
                nearest = min(abs(m-.1349768) for m in sel_m)
                assert np.isclose(nearest, float(data["dm_gg_pi0"][i][slot]), atol=1e-5)
            else:
                assert float(data["dm_gg_pi0"][i][slot]) <= -998.
            counts["all_raw_pairs"] += len(raw_m)
            counts["same_hemi_all_pairs"] += len(same_m)
            counts["same_hemi_selected_pairs"] += len(sel_m)
    with uproot.open(args.baseline) as root:
        old = root["events"].arrays(["event_entry", "lb_mass"],
                                    entry_stop=args.max_input_events, library="ak", how=dict)
    old_mass = {int(entry): ak.to_list(masses) for entry, masses in
                zip(old["event_entry"], old["lb_mass"])
                if int(entry) < args.max_input_events}
    trial_mass = {int(entry): ak.to_list(masses) for entry, masses in
                  zip(data["event_entry"], data["lb_mass"])}
    assert old_mass.keys() == trial_mass.keys(), "Candidate-bearing event set changed"
    for entry in old_mass:
        assert np.allclose(old_mass[entry], trial_mass[entry], atol=1e-6), entry
    counts["baseline_candidate_match"] = True
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
