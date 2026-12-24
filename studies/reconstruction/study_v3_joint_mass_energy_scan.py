#!/usr/bin/env python3
"""Scan Λ mass and Λb energy cuts jointly on a frozen Stage 1 candidate audit."""

# Author: Renato Quagliani (rquaglia@cern.ch)

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq
import v3_plot_style  # noqa: F401 - activates the shared mplhep LHCb style


def input_arrays(prepared):
    paths = [prepared / "signal_-1_audit.parquet", *sorted(prepared.glob("zbb_*_audit.parquet"))]
    arrays = {"signal_direct": {key: [] for key in ("delta", "energy", "event")},
              "signal_wrong": {key: [] for key in ("delta", "energy", "event")},
              "zbb_nonmatched": {key: [] for key in ("delta", "energy", "event")}}
    for path in paths:
        table = pq.read_table(path, columns=["source_id", "event_entry", "lambda_mass",
                                             "lb_E", "pass_fit", "truth_matched"])
        fit = table["pass_fit"].to_numpy(zero_copy_only=False)
        truth = table["truth_matched"].to_numpy(zero_copy_only=False) == 1
        source = table["source_id"].to_numpy(zero_copy_only=False).astype(np.int64)
        entry = table["event_entry"].to_numpy(zero_copy_only=False).astype(np.int64)
        event = (source+2)*(1 << 32)+entry
        delta = abs(table["lambda_mass"].to_numpy(zero_copy_only=False)-1.115683)*1000.
        energy = table["lb_E"].to_numpy(zero_copy_only=False)
        groups = (("signal_direct", fit & truth), ("signal_wrong", fit & ~truth)) \
            if path.name.startswith("signal_") else (("zbb_nonmatched", fit & ~truth),)
        for name, mask in groups:
            arrays[name]["delta"].append(delta[mask])
            arrays[name]["energy"].append(energy[mask])
            arrays[name]["event"].append(event[mask])
    return {name: {key: np.concatenate(parts) for key, parts in content.items()}
            for name, content in arrays.items()}


def counts(data, width, energy_min):
    mask = (data["delta"] <= width) & np.isfinite(data["energy"]) & \
        (data["energy"] >= energy_min)
    return int(np.sum(mask)), int(len(np.unique(data["event"][mask])))


def best_energy(signal, width, needed):
    energies = signal["energy"][(signal["delta"] <= width) & np.isfinite(signal["energy"])]
    if len(energies) < needed:
        return None
    return float(np.partition(energies, len(energies)-needed)[len(energies)-needed])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--target-signal-retention", type=float, default=0.99,
                    help="Fraction of fit-range Stage 1 direct candidates to retain jointly")
    args = ap.parse_args()
    if not 0 < args.target_signal_retention <= 1:
        ap.error("Target retention must be in (0,1]")
    summary_path = args.prepared_dir / "summary.json"
    summary = json.loads(summary_path.read_text())
    if summary["scenario"] != "lambda5_same_hemi_all" or summary["max_output_events_per_file"] is not None:
        raise ValueError("Need the frozen full-output lambda5_same_hemi_all audit")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    data = input_arrays(args.prepared_dir)
    denominator = {name: len(item["energy"]) for name, item in data.items()}
    if denominator["signal_direct"] != summary["stage_counts"]["signal"]["fit"]["direct_candidates"]:
        raise ValueError("Signal audit count does not match frozen summary")
    if denominator["zbb_nonmatched"] != summary["stage_counts"]["zbb"]["fit"]["background_candidates"]:
        raise ValueError("Zbb audit count does not match frozen summary")
    widths = [5., 7.5, 10., 12.5, 15.]
    targets = sorted(set(np.arange(0.97, 0.996, 0.0025).round(4).tolist() +
                         [args.target_signal_retention, 0.98, 0.99, 0.995]))
    rows = []
    for target in targets:
        required = int(np.ceil(target*denominator["signal_direct"]-1e-9))
        for width in widths:
            energy_min = best_energy(data["signal_direct"], width, required)
            if energy_min is None:
                continue
            signal_n, signal_events = counts(data["signal_direct"], width, energy_min)
            wrong_n, wrong_events = counts(data["signal_wrong"], width, energy_min)
            zbb_n, zbb_events = counts(data["zbb_nonmatched"], width, energy_min)
            rows.append({"target_signal_retention": target,
                         "lambda_half_window_mev": width, "lb_E_min_gev_inclusive": energy_min,
                         "direct_signal_candidates": signal_n, "direct_signal_events": signal_events,
                         "direct_signal_retention_vs_stage1_fit": signal_n/denominator["signal_direct"],
                         "signal_wrong_candidates": wrong_n, "signal_wrong_events": wrong_events,
                         "zbb_nonmatched_candidates": zbb_n, "zbb_nonmatched_events": zbb_events,
                         "zbb_candidate_retention_vs_stage1_fit": zbb_n/denominator["zbb_nonmatched"],
                         "zbb_event_rate_per_processed_input": zbb_events/summary["events_processed"]["zbb"]})
    with (args.output_dir / "joint_frontier.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    trial_rows = []
    for width in widths:
        for energy_min in (0., 7., 8., 9., 9.5, 10., 10.5, 11., 11.5, 12.):
            signal_n, signal_events = counts(data["signal_direct"], width, energy_min)
            zbb_n, zbb_events = counts(data["zbb_nonmatched"], width, energy_min)
            trial_rows.append({"lambda_half_window_mev": width,
                               "lb_E_min_gev_inclusive": energy_min,
                               "direct_signal_candidates": signal_n,
                               "signal_retention_vs_stage1_fit": signal_n/denominator["signal_direct"],
                               "zbb_nonmatched_candidates": zbb_n,
                               "zbb_nonmatched_events": zbb_events,
                               "zbb_candidate_retention_vs_stage1_fit": zbb_n/denominator["zbb_nonmatched"]})
    with (args.output_dir / "fixed_energy_grid.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(trial_rows[0]))
        writer.writeheader()
        writer.writerows(trial_rows)
    fig, ax = plt.subplots(figsize=(8, 5.5), constrained_layout=True)
    for width in widths:
        part = [row for row in rows if row["lambda_half_window_mev"] == width]
        ax.plot([row["direct_signal_retention_vs_stage1_fit"] for row in part],
                [row["zbb_candidate_retention_vs_stage1_fit"] for row in part],
                "o-", label=f"Λ⁰ ±{width:g} MeV")
    ax.axvline(args.target_signal_retention, color="#555", linestyle="--",
               label=f"Signal target {args.target_signal_retention:.1%}")
    ax.set(xlabel="Direct Physics candidate retention / fit-range Stage 1",
           ylabel="Nonmatched Zbb candidate retention / fit-range Stage 1",
           title="Joint Λ⁰ mass-window and Λb-energy scan • no photon veto")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper left", fontsize=8, ncol=2)
    fig.savefig(args.output_dir / "joint_frontier.png", dpi=160)
    plt.close(fig)
    matched = [row for row in rows if row["target_signal_retention"] == args.target_signal_retention]
    best = min(matched, key=lambda row: row["zbb_nonmatched_candidates"])
    manifest = {"command": sys.argv,
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "prepared_summary": str(summary_path),
                "prepared_summary_sha256": hashlib.sha256(summary_path.read_bytes()).hexdigest(),
                "processed_events": summary["events_processed"],
                "denominator": "fit-range Stage 1 candidates, before the offline Lambda mass cut",
                "fit_range_baseline_candidates": denominator,
                "target_signal_retention": args.target_signal_retention,
                "best_joint_cut_on_this_sample": best,
                "note": "Thresholds chosen and evaluated on the same candidates; exploratory. No photon veto or BDT applied."}
    (args.output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"baseline": denominator, "best": best}, indent=2))


if __name__ == "__main__":
    main()
