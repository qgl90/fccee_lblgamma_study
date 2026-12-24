#!/usr/bin/env python3
"""Stream a finished stage-1 ROOT tuple and verify new candidate-vector fields."""

import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot


CHECK_BRANCHES = (
    "lb_thrust_cos", "opp_hemi_px", "opp_hemi_py", "opp_hemi_pz",
    "opp_hemi_p", "opp_hemi_energy", "opp_hemi_n", "z_partial_deltaE",
    "z_partial_px", "z_partial_py", "z_partial_pz", "z_partial_deltaP",
    "z_full_deltaE", "z_full_px", "z_full_py", "z_full_pz",
    "z_full_deltaP", "arm_alpha", "arm_qt",
    "gamma_combo_same_hemi_all_mass", "gamma_combo_same_hemi_all_index",
    "gamma_combo_same_hemi_selected_mass",
    "gamma_combo_same_hemi_selected_index",
) + tuple(
    f"iso_{cone}_{kind}_{metric}"
    for cone in ("R02", "R03", "R05", "R07", "R10", "R70")
    for kind in ("all", "charged", "neutral")
    for metric in ("px", "py", "pz", "p", "energy", "n")) + tuple(
    f"iso_{cone}_charged_{metric}"
    for cone in ("R02", "R03", "R05", "R07", "R10", "R70")
    for metric in ("d0_min", "d0_max", "absd0_min", "absd0_max", "n_d0"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    total_events = total_candidates = total_true = 0
    with uproot.open(args.input, handler=uproot.source.file.MemmapSource) as root:
        tree = root["events"]
        needed = {"event_entry", "n_lb", "lb_mass", "lb_truth_matched"}
        needed.update(CHECK_BRANCHES)
        missing = needed-set(tree.keys())
        if missing:
            raise ValueError(f"Missing branches: {sorted(missing)}")
        branch_count = len(tree.keys())
        for block in tree.iterate(list(needed), step_size=3000, library="ak",
                                  how=dict):
            sizes = ak.to_numpy(block["n_lb"])
            if not np.array_equal(sizes, ak.to_numpy(ak.num(block["lb_mass"]))):
                raise ValueError("n_lb differs from lb_mass vector length")
            for name in CHECK_BRANCHES:
                if not np.array_equal(sizes, ak.to_numpy(ak.num(block[name]))):
                    raise ValueError(f"Candidate-vector length mismatch: {name}")
            total_events += len(sizes)
            total_candidates += int(sizes.sum())
            total_true += int(ak.sum(ak.flatten(block["lb_truth_matched"])))
    result = {
        "input": str(args.input), "candidate_bearing_events": total_events,
        "candidate_rows": total_candidates,
        "truth_matched_candidates": total_true,
        "root_branch_count": branch_count,
        "checked_new_candidate_branches": len(CHECK_BRANCHES),
        "candidate_vector_lengths": "passed",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
