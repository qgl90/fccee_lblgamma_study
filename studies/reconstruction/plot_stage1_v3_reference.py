#!/usr/bin/env python3
"""Make reusable v3 candidate Parquets and normalized Physics/Zbb comparisons.

Input is the frozen, mass-window preparation made by prepare_offline_bdt.py.
Truth identifies plotted signal/background categories only; all candidate cuts
use reconstructed pass flags. Each output Parquet preserves every input column.
"""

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
import pyarrow as pa
import pyarrow.parquet as pq
from v3_plot_style import DIAGNOSTIC_LABELS, diagnostic_axis_label


KINEMATICS = ["proton_p", "proton_E", "pion_p", "pion_E", "gamma_p",
              "gamma_E", "lambda_p", "lambda_E", "lb_p", "lb_E"]
RECOIL = ["opp_hemi_p", "opp_hemi_energy", "z_partial_deltaE",
          "z_partial_deltaP", "z_full_deltaE", "z_full_deltaP",
          "lb_thrust_cos", "lambda_flight_xyz_sig"]
DIAGNOSTICS = ["lambda_mass", "lb_mass", "d_pi0", "d_eta", "min_pair"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def selected_values(table, name, mask):
    return table[name].to_numpy(zero_copy_only=False)[mask]


def valid(values):
    return values[np.isfinite(values) & (values > -998)]


def ranges(signal, background, name):
    both = np.concatenate((signal, background))
    if not len(both):
        return 0., 1.
    low, high = np.quantile(both, [0.002, 0.998])
    if low == high:
        low, high = low - 0.5, high + 0.5
    return float(low), float(high)


def unit_hist(ax, values, edges, label, color):
    inside = values[(values >= edges[0]) & (values <= edges[-1])]
    if len(values):
        counts = np.histogram(inside, edges)[0] / len(values)
        ax.stairs(counts, edges, label=f"{label} (n={len(values):,})", color=color,
                  linewidth=1.5)


def plot_group(names, arrays, wrong_arrays, out, title):
    names = [name for name in names if name in arrays]
    if not names:
        return
    for start in range(0, len(names), 12):
        page = names[start:start+12]
        fig, axes = plt.subplots(3, 4, figsize=(17, 11), constrained_layout=True)
        for ax, name in zip(axes.flat, page):
            signal, background = (valid(x) for x in arrays[name])
            lo, hi = ranges(signal, background, name)
            edges = np.linspace(lo, hi, 51)
            unit_hist(ax, signal, edges, "Truth-matched Physics", "#2563a6")
            unit_hist(ax, background, edges, "Z→bb candidates", "#d97931")
            unit_hist(ax, valid(wrong_arrays[name]), edges, "Physics wrong combinations", "#78818b")
            ax.set_title(DIAGNOSTIC_LABELS.get(name, name.replace("_", " ")), fontsize=10)
            ax.set_ylabel("Fraction within category / bin")
            ax.set_xlabel(diagnostic_axis_label(name) or ("GeV" if name.endswith(("_p", "_E", "energy", "deltaE", "deltaP"))
                          or name in ("d_pi0", "d_eta", "min_pair", "lb_mass", "lambda_mass")
                          else "Value"))
            ax.grid(alpha=0.2)
        for ax in axes.flat[len(page):]:
            ax.axis("off")
        axes.flat[0].legend(fontsize=8)
        fig.suptitle(title + f"  •  page {start//12+1}", fontsize=15)
        fig.savefig(out.parent / f"{out.stem}_{start//12+1}.png", dpi=150)
        plt.close(fig)


def best_cut(signal, background, retention):
    """Exploratory one-variable threshold, measured on these same candidates."""
    if len(signal) < 2 or not len(background):
        return None
    usable = valid(signal)
    allowed_loss = int(np.floor((1-retention) * len(signal) + 1e-9))
    allowed_valid_loss = allowed_loss - (len(signal) - len(usable))
    if allowed_valid_loss < 0:
        return None
    ordered = np.sort(usable)
    options = []
    for direction, index in (("min", allowed_valid_loss),
                             ("max", len(ordered)-allowed_valid_loss-1)):
        threshold = float(ordered[index])
        signal_pass = (signal >= threshold) if direction == "min" else (signal <= threshold)
        background_pass = (background >= threshold) if direction == "min" else (background <= threshold)
        keep_s = np.mean(signal_pass & np.isfinite(signal) & (signal > -998))
        keep_b = np.mean(background_pass & np.isfinite(background) & (background > -998))
        options.append((keep_b, direction, threshold, keep_s))
    bg, direction, threshold, sig = min(options)
    return {"direction": direction, "threshold": threshold,
            "signal_retention": float(sig), "zbb_candidate_retention": float(bg)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--selection", choices=("mass5", "mass5_pi0"), default="mass5_pi0")
    ap.add_argument("--cones", nargs="+", default=["R02", "R05", "R10", "R20"])
    ap.add_argument("--variables", nargs="+",
                    help="Plot only these saved scalar columns, for a quick custom comparison")
    ap.add_argument("--min-signal-retention", type=float, default=0.99)
    ap.add_argument("--allow-pilot", action="store_true",
                    help="Permit capped input for code validation; no physical event denominator")
    ap.add_argument("--no-copy", action="store_true",
                    help="Draw and scan only; use input Parquets as reference")
    args = ap.parse_args()
    if not 0 < args.min_signal_retention < 1:
        ap.error("--min-signal-retention must lie between 0 and 1")
    if args.no_copy and args.selection != "mass5":
        ap.error("--no-copy is valid only for mass5, where inputs already contain the selection")
    summary_path = args.prepared_dir / "summary.json"
    summary = json.loads(summary_path.read_text())
    if summary["scenario"] != "lambda5_same_hemi_all":
        raise ValueError("Need a lambda5_same_hemi_all preparation")
    if summary["max_output_events_per_file"] is not None and not args.allow_pilot:
        raise ValueError("Capped pilot input needs --allow-pilot; input event denominator is unavailable")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    refs = args.output_dir / "candidates"
    if not args.no_copy:
        refs.mkdir(exist_ok=True)
    names = KINEMATICS + RECOIL + DIAGNOSTICS if args.variables is None else args.variables.copy()
    if args.variables is None:
        for center in ("iso", "lambda0_iso"):
            for cone in args.cones:
                for kind in ("all", "charged", "neutral"):
                    names.extend(f"{center}_{cone}_{kind}_{metric}" for metric in ("energy", "p", "n"))
    names = list(dict.fromkeys(names))
    values = {name: {"signal": [], "zbb": [], "wrong": []} for name in names}
    counts = {sample: {"mass5_candidates": 0, "selected_candidates": 0,
                       "mass5_events": 0, "selected_events": 0,
                       "selected_direct_candidates": 0, "selected_direct_events": 0,
                       "selected_nonmatched_events": 0} for sample in ("signal", "zbb")}
    records = []
    for index, record in enumerate(summary["records"], 1):
        sample = "signal" if record["source_id"] == -1 else "zbb"
        stem = f"{sample}_{record['source_id']}"
        input_path = args.prepared_dir / f"{stem}_selected.parquet"
        table = pq.read_table(input_path)
        missing = set(names) - set(table.column_names)
        if missing:
            raise ValueError(f"{input_path} lacks {sorted(missing)}")
        keep = table["pass_pi0"].to_numpy(zero_copy_only=False) if args.selection == "mass5_pi0" else np.ones(table.num_rows, bool)
        chosen = table.filter(pa.array(keep))
        output_path = refs / f"{stem}.parquet"
        if not args.no_copy:
            pq.write_table(chosen, output_path, compression="zstd")
        else:
            output_path = input_path
        source_counts = counts[sample]
        source_counts["mass5_candidates"] += table.num_rows
        source_counts["selected_candidates"] += chosen.num_rows
        source_counts["mass5_events"] += len(np.unique(table["event_entry"].to_numpy(zero_copy_only=False)))
        source_counts["selected_events"] += len(np.unique(chosen["event_entry"].to_numpy(zero_copy_only=False)))
        labels = chosen["truth_matched"].to_numpy(zero_copy_only=False)
        event_ids = chosen["event_entry"].to_numpy(zero_copy_only=False)
        source_counts["selected_direct_candidates"] += int(np.sum(labels == 1))
        source_counts["selected_direct_events"] += len(np.unique(event_ids[labels == 1]))
        source_counts["selected_nonmatched_events"] += len(np.unique(event_ids[labels != 1]))
        mask = labels == 1 if sample == "signal" else labels != 1
        for name in names:
            values[name][sample].append(selected_values(chosen, name, mask))
            if sample == "signal":
                values[name]["wrong"].append(selected_values(chosen, name, labels != 1))
        records.append({"source_id": record["source_id"], "input": str(input_path),
                        "output": str(output_path), "selected_candidates": chosen.num_rows,
                        "events_processed": record["events_processed"]})
        if index % 25 == 0 or index == len(summary["records"]):
            print(f"Compared {index}/{len(summary['records'])} source files", flush=True)
    arrays = {name: (np.concatenate(item["signal"]), np.concatenate(item["zbb"]))
              for name, item in values.items()}
    wrong_arrays = {name: np.concatenate(item["wrong"]) for name, item in values.items()}
    zbb_events = summary["events_processed"].get("zbb")
    sample_note = (f"{len(summary['zbb_chunk_ids'])} Zbb chunks"
                   + (f", {zbb_events/1e6:.1f}M processed events" if zbb_events else ", pilot"))
    title = (f"v3 Stage 1 • Λ window ±5 MeV • "
             f"{'same-hemisphere π⁰ veto' if args.selection == 'mass5_pi0' else 'no photon veto'}"
             f"\n{sample_note}")
    plots = args.output_dir / "plots"
    plots.mkdir(exist_ok=True)
    if args.variables is not None:
        plot_group(names, arrays, wrong_arrays, plots / "custom.png", title + " • custom variables")
    else:
        plot_group(KINEMATICS, arrays, wrong_arrays, plots / "kinematics.png", title + " • reconstructed kinematics")
        plot_group(RECOIL, arrays, wrong_arrays, plots / "recoil.png", title + " • event balance and thrust")
        plot_group(DIAGNOSTICS, arrays, wrong_arrays, plots / "selection.png", title + " • selection diagnostics")
        for center in ("iso", "lambda0_iso"):
            for cone in args.cones:
                group = [f"{center}_{cone}_{kind}_{metric}" for kind in ("all", "charged", "neutral")
                         for metric in ("energy", "p", "n")]
                plot_group(group, arrays, wrong_arrays, plots / f"{center}_{cone}.png",
                           title + f" • {center} {cone} activity")
    cut_rows = []
    for name, (signal, background) in arrays.items():
        if name in DIAGNOSTICS:
            continue
        result = best_cut(signal, background, args.min_signal_retention)
        if result:
            cut_rows.append({"variable": name, "signal_n": len(signal),
                             "zbb_n": len(background), **result})
    cut_rows.sort(key=lambda row: row["zbb_candidate_retention"])
    counts["signal"]["selected_wrong_candidates"] = (
        counts["signal"]["selected_candidates"] - counts["signal"]["selected_direct_candidates"])
    counts["zbb"]["selected_nonmatched_candidates"] = (
        counts["zbb"]["selected_candidates"] - counts["zbb"]["selected_direct_candidates"])
    with (args.output_dir / "single_variable_cut_scan.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(cut_rows[0]) if cut_rows else
                                ["variable", "signal_n", "zbb_n", "direction", "threshold",
                                 "signal_retention", "zbb_candidate_retention"])
        writer.writeheader()
        writer.writerows(cut_rows)
    manifest = {"command": sys.argv, "comparison_script_sha256": digest(Path(__file__)),
                "selection": args.selection, "selection_description": title,
                "prepared_summary": str(summary_path), "prepared_summary_sha256": digest(summary_path),
                "zbb_catalog": summary["zbb_catalog"], "zbb_catalog_sha256": summary["zbb_catalog_sha256"],
                "stage1_config": summary["stage1_config"], "stage1_config_sha256": summary["stage1_config_sha256"],
                "fccanalyses_revision": summary["fccanalyses_revision"],
                "processed_events": summary["events_processed"], "counts": counts,
                "candidate_cut_denominator": "truth-matched Physics candidates and nonmatched Zbb candidates after the named offline selection",
                "candidate_tables": records,
                "note": "Zbb catalog is a frozen, incomplete Condor campaign snapshot. Cut scan uses the plotted data for discovery only; no independent validation or physical yield projection."}
    (args.output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"selection": args.selection, "counts": counts,
                      "best_single_variable_cuts": cut_rows[:10]}, indent=2))


if __name__ == "__main__":
    main()
