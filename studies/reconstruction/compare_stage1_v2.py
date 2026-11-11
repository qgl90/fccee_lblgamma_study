#!/usr/bin/env python3
"""Compare paired stage-1 ROOT tuples by event and reconstructed candidate key.

The output tree may be reordered by multithreading, and historical
``event_entry`` assignments can differ across jobs. Match physical events by
their reconstructed PV/thrust fingerprint, then candidates by charge
hypothesis and daughter indices. Report candidate-set changes separately
from changes in shared reconstructed/truth labels. This is a diagnostic;
truth fields are never selection inputs.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import awkward as ak
import uproot

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


KEYS = ("lb_sign", "lb_proton_index", "lb_pion_index", "lb_photon_index")
EVENT_FIELDS = ("n_tracks", "n_photons", "thrust_value", "thrust_x",
                "thrust_y", "thrust_z", "pv_x", "pv_y", "pv_z")
LABELS = (
    "lb_truth_matched", "lb_mass_hypothesis_correct",
    "lb_truth_lb_mc_index", "lb_truth_neutral_mc_index",
    "lb_truth_cos_theta_p", "lb_cos_theta_p", "lb_mass",
    "lb_lambda_mass", "lb_same_hemisphere", "lb_lambda_thrust_cos",
    "lb_neutral_thrust_cos",
)
INTEGER_LABELS = {
    "lb_truth_matched", "lb_mass_hypothesis_correct", "lb_truth_lb_mc_index",
    "lb_truth_neutral_mc_index", "lb_same_hemisphere",
}
BRANCHES = ("event_entry", "n_lb") + EVENT_FIELDS + KEYS + LABELS


def read_candidates(path):
    candidates = {}
    events = {}
    output_entries = set()
    with uproot.open(path, handler=uproot.source.file.MemmapSource) as root:
        tree = root["events"]
        absent = set(BRANCHES) - set(tree.keys())
        if absent:
            raise ValueError(f"{path}: missing branches {sorted(absent)}")
        for block in tree.iterate(list(BRANCHES), step_size=5000, library="ak",
                                  how=dict):
            entries = ak.to_list(block["event_entry"])
            counts = ak.to_list(block["n_lb"])
            fields = {name: ak.to_list(block[name])
                      for name in EVENT_FIELDS+KEYS+LABELS}
            for row, (entry, count) in enumerate(zip(entries, counts)):
                entry = int(entry)
                if entry in output_entries:
                    raise ValueError(f"{path}: duplicate event_entry {entry}")
                output_entries.add(entry)
                fingerprint = tuple(fields[name][row] for name in EVENT_FIELDS)
                if fingerprint in events:
                    raise ValueError(f"{path}: duplicate event fingerprint {fingerprint}")
                events[fingerprint] = entry
                if count != len(fields[KEYS[0]][row]):
                    raise ValueError(f"{path}: n_lb mismatch in event {entry}")
                for slot in range(count):
                    key = (fingerprint,) + tuple(
                        int(fields[name][row][slot]) for name in KEYS)
                    if key in candidates:
                        raise ValueError(f"{path}: duplicate candidate key {key}")
                    candidates[key] = {
                        **{name: fields[name][row][slot] for name in LABELS},
                        "event_entry": entry,
                    }
    return events, candidates


def equal(a, b, name):
    if name in INTEGER_LABELS:
        return int(a) == int(b)
    return math.isclose(float(a), float(b), rel_tol=1e-6, abs_tol=1e-5)


def plot_comparison(old, new, output):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for ax, (field, bins, xlabel) in zip(axes, (
            ("lb_mass", np.linspace(4.5, 6.5, 81), r"Reconstructed $m(\Lambda\gamma)$ [GeV]"),
            ("lb_cos_theta_p", np.linspace(-1, 1, 61), r"Reconstructed $\cos\theta_p$"))):
        for label, candidates, color in (("Previous", old, "#3b5b92"),
                                         ("Stage1 v2", new, "#c46a2d")):
            values = np.fromiter((float(row[field]) for row in candidates.values()),
                                 dtype=np.float64, count=len(candidates))
            ax.hist(values, bins=bins, histtype="step", linewidth=1.8,
                    label=f"{label} ({len(values):,} candidates)", color=color)
        ax.set(xlabel=xlabel, ylabel="Candidates / bin")
        ax.grid(alpha=0.2)
        ax.legend(frameon=False, fontsize=9)
    fig.suptitle("Stage1 tuple comparison on the same generated sample")
    fig.savefig(output, dpi=180)
    plt.close(fig)


def example(key, rows):
    fingerprint = key[0]
    return {"event_fingerprint_sha256": hashlib.sha256(
                repr(fingerprint).encode()).hexdigest()[:16],
            "event_entry": rows[key]["event_entry"],
            **dict(zip(KEYS, key[1:]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", type=Path, required=True)
    parser.add_argument("--new", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    old_events, old = read_candidates(args.old)
    new_events, new = read_candidates(args.new)
    old_keys, new_keys = set(old), set(new)
    common = old_keys & new_keys
    mismatch_counts = {name: 0 for name in LABELS}
    mismatch_examples = {name: [] for name in LABELS}
    for key in common:
        for name in LABELS:
            if not equal(old[key][name], new[key][name], name):
                mismatch_counts[name] += 1
                if len(mismatch_examples[name]) < 5:
                    mismatch_examples[name].append({
                        "candidate": example(key, old), "new_event_entry":
                        new[key]["event_entry"], "old": old[key][name],
                        "new": new[key][name]})
    remapped = [fp for fp in old_events.keys() & new_events.keys()
                if old_events[fp] != new_events[fp]]
    result = {
        "old": str(args.old), "new": str(args.new),
        "candidate_key": ("event fingerprint",) + KEYS,
        "event_fingerprint_fields": EVENT_FIELDS,
        "event_entry_is_not_stable_across_runs": bool(remapped),
        "common_events_with_changed_event_entry": len(remapped),
        "changed_event_entry_examples": [
            {"old": old_events[fp], "new": new_events[fp]}
            for fp in remapped[:10]],
        "float_tolerance": {"relative": 1e-6, "absolute": 1e-5},
        "old_candidate_bearing_events": len(old_events),
        "new_candidate_bearing_events": len(new_events),
        "common_candidate_bearing_events": len(old_events.keys() &
                                               new_events.keys()),
        "old_candidates": len(old), "new_candidates": len(new),
        "old_truth_matched_candidates": sum(bool(row["lb_truth_matched"])
                                             for row in old.values()),
        "new_truth_matched_candidates": sum(bool(row["lb_truth_matched"])
                                             for row in new.values()),
        "common_candidates": len(common),
        "old_only_candidates": len(old_keys-new_keys),
        "new_only_candidates": len(new_keys-old_keys),
        "old_only_truth_matched_candidates": sum(
            bool(old[key]["lb_truth_matched"]) for key in old_keys-new_keys),
        "new_only_truth_matched_candidates": sum(
            bool(new[key]["lb_truth_matched"]) for key in new_keys-old_keys),
        "old_only_examples": [example(key, old) for key in
                              list(old_keys-new_keys)[:10]],
        "new_only_examples": [example(key, new) for key in
                              list(new_keys-old_keys)[:10]],
        "shared_label_mismatch_counts": mismatch_counts,
        "shared_label_mismatch_examples": mismatch_examples,
        "all_shared_labels_match": all(n == 0 for n in mismatch_counts.values()),
        "identical_candidate_set_and_labels": old_keys == new_keys and
            all(n == 0 for n in mismatch_counts.values()),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    plot_comparison(old, new, args.output.with_suffix(".png"))
    print(json.dumps({key: value for key, value in result.items()
                      if key not in {"old_only_examples", "new_only_examples",
                                     "changed_event_entry_examples",
                                     "shared_label_mismatch_examples"}}, indent=2))


if __name__ == "__main__":
    main()
