#!/usr/bin/env python3
"""Overlay saved stage-1 observables directly from existing ROOT files.

The three forced-mode inputs are flattened candidate ROOT trees. Inclusive
Z->bb inputs are unflattened Condor chunk trees; Lambda variables are joined
to each Lambda_b candidate with lb_lambda_slot. No new selection is applied.
"""

import argparse
import json
import os
from pathlib import Path
import tempfile

os.environ["MPLCONFIGDIR"] = str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig")
os.environ["XDG_CACHE_HOME"] = str(Path(tempfile.gettempdir()) / "lblgamma-cache")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import awkward as ak
import numpy as np
import uproot


CLASSES = {
    "phsp_direct": ("PHSP direct", "#1f77b4", "-"),
    "phsp_wrong": ("PHSP wrong combinations", "#6baed6", "--"),
    "physics_direct": ("Physics direct", "#2ca02c", "-"),
    "physics_wrong": ("Physics wrong combinations", "#98df8a", "--"),
    "eta_feeddown": ("Eta feed-down", "#9467bd", "-"),
    "eta_wrong": ("Eta wrong combinations", "#c5b0d5", "--"),
    "zbb_other": ("Inclusive Zbb other", "#d62728", "-"),
}
FEATURES = {
    "iso_R03_noLambda": (np.linspace(0, 1.5, 51), "Photon isolation R=0.3, Lambda daughters removed"),
    "iso_R05_noLambda": (np.linspace(0, 2.5, 51), "Photon isolation R=0.5, Lambda daughters removed"),
    "lambda_d0_abs_sig": (np.geomspace(.1, 1.e4, 51), "Absolute Lambda d0 significance"),
    "lambda_flight_rxy_sig": (np.geomspace(2, 1.e4, 51), "Lambda flight Rxy significance"),
    "dm_gg_pi0": (np.linspace(0, .5, 51), "Nearest selected-photon |m(gg)-m(pi0)| [GeV]"),
    "E_gamma2": (np.linspace(0, 30, 51), "Best pi0-partner photon energy [GeV]"),
    "lb_mass": (np.linspace(4.5, 6.5, 51), "Reconstructed m(Lambda gamma) [GeV]"),
}
ETA_TRUTH = (
    "proton_mc_parent_index", "pion_mc_parent_index", "proton_mc_parent_pdg",
    "mass_hypothesis_correct", "photon_mc_parent_pdg",
    "proton_mc_grandparent_index", "photon_mc_grandparent_index",
    "proton_mc_grandparent_pdg",
)
FLAT_BRANCHES = ["truth_matched", "lb_sign", "iso_R03_noLambda",
                 "iso_R05_noLambda", "lambda_d0_sig", "lambda_flight_rxy_sig",
                 "dm_gg_pi0", "E_gamma2", "lb_mass", "gamma2_index"]
ZBB_BRANCHES = ["lb_truth_matched", "lb_sign", "lb_lambda_slot",
                "iso_R03_noLambda", "iso_R05_noLambda", "lambda_d0_sig",
                "lambda_flight_rxy_sig", "dm_gg_pi0", "E_gamma2",
                "lb_mass", "gamma2_index"]


def record():
    return {"candidates": 0, "positive_sign": 0, "negative_sign": 0,
            "with_selected_partner": 0,
            "hist": {name: np.zeros(len(bins) - 1, dtype=np.int64)
                     for name, (bins, _) in FEATURES.items()},
            "in_plotted_range": {name: 0 for name in FEATURES}}


def as_numpy(array):
    return np.asarray(ak.to_numpy(array))


def eta_match(block):
    p = as_numpy(block["proton_mc_parent_index"])
    gp = as_numpy(block["proton_mc_grandparent_index"])
    return ((p >= 0) & (p == as_numpy(block["pion_mc_parent_index"])) &
            (np.abs(as_numpy(block["proton_mc_parent_pdg"])) == 3122) &
            (as_numpy(block["mass_hypothesis_correct"]) == 1) &
            (np.abs(as_numpy(block["photon_mc_parent_pdg"])) == 221) &
            (gp >= 0) & (gp == as_numpy(block["photon_mc_grandparent_index"])) &
            (np.abs(as_numpy(block["proton_mc_grandparent_pdg"])) == 5122))


def fill(results, key, mask, features, sign, partner):
    r = results[key]
    r["candidates"] += int(mask.sum())
    r["positive_sign"] += int(np.count_nonzero(mask & (sign == 1)))
    r["negative_sign"] += int(np.count_nonzero(mask & (sign == -1)))
    r["with_selected_partner"] += int(np.count_nonzero(mask & partner))
    for name, (bins, _) in FEATURES.items():
        values = features[name]
        valid = mask & np.isfinite(values) & (values >= bins[0]) & (values <= bins[-1])
        # -999 is the missing sentinel for scalar photon-partner fields.
        if name == "lambda_d0_abs_sig":
            valid &= features["lambda_d0_sig_raw"] > -998.
        counts, _ = np.histogram(values[valid], bins=bins)
        r["hist"][name] += counts
        r["in_plotted_range"][name] += int(valid.sum())


def features_from_arrays(arrays):
    features = {name: np.asarray(arrays[name], dtype=float) for name in FEATURES
                if name not in ("lambda_d0_abs_sig",)}
    raw = np.asarray(arrays["lambda_d0_sig"], dtype=float)
    features["lambda_d0_abs_sig"] = np.abs(raw)
    features["lambda_d0_sig_raw"] = raw
    return features


def read_forced(path, mode, results, max_events):
    branches = FLAT_BRANCHES + (list(ETA_TRUTH) if mode == "eta" else [])
    with uproot.open(path, handler=uproot.source.file.MultithreadedFileSource) as root:
        tree = root["events"]
        stop = min(max_events, tree.num_entries) if max_events else tree.num_entries
        for block in tree.iterate(branches, library="ak", step_size=20_000,
                                  entry_stop=stop):
            arrays = {name: as_numpy(block[name]) for name in FLAT_BRANCHES}
            features = features_from_arrays(arrays)
            sign = arrays["lb_sign"]
            partner = arrays["gamma2_index"] >= 0
            if mode == "eta":
                truth = eta_match(block)
                prefix, target = "eta", "feeddown"
            else:
                truth = arrays["truth_matched"] == 1
                prefix, target = mode, "direct"
            fill(results, f"{prefix}_{target}", truth, features, sign, partner)
            fill(results, f"{prefix}_wrong", ~truth, features, sign, partner)
    return stop


def read_zbb(path, results, max_events):
    with uproot.open(path, handler=uproot.source.file.MultithreadedFileSource) as root:
        tree = root["events"]
        stop = min(max_events, tree.num_entries) if max_events else tree.num_entries
        for block in tree.iterate(ZBB_BRANCHES, library="ak", step_size=500,
                                  entry_stop=stop):
            slots = block["lb_lambda_slot"]
            arrays = {}
            for name in FEATURES:
                if name == "lambda_d0_abs_sig":
                    continue
                source = block[name][slots] if name in ("lambda_flight_rxy_sig",) else block[name]
                arrays[name] = as_numpy(ak.flatten(source, axis=1))
            arrays["lambda_d0_sig"] = as_numpy(ak.flatten(block["lambda_d0_sig"][slots], axis=1))
            features = features_from_arrays(arrays)
            truth = as_numpy(ak.flatten(block["lb_truth_matched"], axis=1)) == 1
            sign = as_numpy(ak.flatten(block["lb_sign"], axis=1))
            partner = as_numpy(ak.flatten(block["gamma2_index"], axis=1)) >= 0
            fill(results, "zbb_other", ~truth, features, sign, partner)
    return stop


def plot_panel(results, names, output, title):
    fig, axes = plt.subplots(1, len(names), figsize=(11.5 if len(names) == 1 else 12.4, 5.5))
    axes = np.atleast_1d(axes)
    for ax, name in zip(axes, names):
        bins, xlabel = FEATURES[name]
        for key, (label, color, linestyle) in CLASSES.items():
            r = results[key]
            if r["candidates"]:
                ax.stairs(r["hist"][name] / r["candidates"], bins,
                          label=label, color=color, linestyle=linestyle,
                          linewidth=1.6)
        ax.set(xlabel=xlabel, ylabel="Fraction of class / bin")
        if name in ("lambda_d0_abs_sig", "lambda_flight_rxy_sig"):
            ax.set_xscale("log")
        ax.grid(alpha=.2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .055),
               ncol=4, frameon=False, fontsize=8)
    fig.suptitle(title, y=.98)
    fig.text(.5, .01, "Existing ROOT candidates; each class normalized to its full count. Missing/out-of-range values remain in the denominator.",
             ha="center", fontsize=8)
    fig.tight_layout(rect=(0, .20, 1, .94))
    fig.savefig(output, dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phsp", type=Path, required=True)
    ap.add_argument("--physics", type=Path, required=True)
    ap.add_argument("--eta", type=Path, required=True)
    ap.add_argument("--zbb-catalog", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--max-zbb-chunks", type=int)
    ap.add_argument("--max-events-per-file", type=int,
                    help="Trial cap on ROOT tree entries per input file")
    args = ap.parse_args()
    if ((args.max_zbb_chunks is not None and args.max_zbb_chunks <= 0) or
            (args.max_events_per_file is not None and args.max_events_per_file <= 0)):
        ap.error("Optional caps must be positive")
    catalog = json.loads(args.zbb_catalog.read_text())
    chunks = catalog["chunks"][:args.max_zbb_chunks]
    results = {key: record() for key in CLASSES}
    reads = {}
    for mode, path in (("phsp", args.phsp), ("physics", args.physics),
                       ("eta", args.eta)):
        reads[mode] = {"file": str(path), "tree_entries_read": read_forced(
            path, mode, results, args.max_events_per_file)}
    reads["zbb"] = {"catalog": str(args.zbb_catalog), "chunks": len(chunks),
                    "tree_entries_read": 0}
    for index, item in enumerate(chunks, 1):
        reads["zbb"]["tree_entries_read"] += read_zbb(
            item["root"], results, args.max_events_per_file)
        if index % 50 == 0 or index == len(chunks):
            print(f"Read {index}/{len(chunks)} Zbb ROOT chunks", flush=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, features, title in (
        ("photon_isolation.png", ("iso_R03_noLambda", "iso_R05_noLambda"), "Photon isolation"),
        ("lambda_displacement.png", ("lambda_d0_abs_sig", "lambda_flight_rxy_sig"), "Fitted Lambda displacement"),
        ("photon_partner.png", ("dm_gg_pi0", "E_gamma2"), "Selected-photon partner diagnostics"),
        ("candidate_mass.png", ("lb_mass",), "Nominal Lambda-gamma mass candidates"),
    ):
        plot_panel(results, features, args.output_dir / name, title)
    payload = {"inputs": reads, "classes": {
        key: {name: value for name, value in result.items() if name != "hist"}
        for key, result in results.items()},
        "bins": {key: value[0].tolist() for key, value in FEATURES.items()},
        "histograms": {key: {name: counts.tolist() for name, counts in result["hist"].items()}
                       for key, result in results.items()},
        "note": "Reconstructed ROOT columns only; truth labels split diagnostic categories. No extra cut or physical yield normalization."}
    (args.output_dir / "summary.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps({key: value["candidates"] for key, value in results.items()}, indent=2))


if __name__ == "__main__":
    main()
