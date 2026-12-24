#!/usr/bin/env python3
"""Study a no-veto Λ mass reference and an optional Λb energy threshold."""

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

from plot_stage1_v3_reference import (DIAGNOSTICS, KINEMATICS, RECOIL,
                                      best_cut, plot_group)
from v3_plot_style import diagnostic_axis_label


CONES = ("R02", "R03", "R05", "R07", "R10", "R20")
CENTERS = ("iso", "lambda0_iso")
KINDS = ("all", "charged", "neutral")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_ratios(table):
    energy = table["gamma_E"].to_numpy(zero_copy_only=False).astype(np.float64)
    valid = np.isfinite(energy) & (energy > 0)
    names = []
    for center in CENTERS:
        for cone in CONES:
            for kind in KINDS:
                source = f"{center}_{cone}_{kind}_energy"
                name = f"{source}_over_gamma_E"
                numerator = table[source].to_numpy(zero_copy_only=False)
                ratio = np.divide(numerator, energy, out=np.full(len(energy), np.nan),
                                  where=valid)
                table = table.append_column(name, pa.array(ratio.astype(np.float32)))
                names.append(name)
    return table, names, int(np.sum(~valid))


def count_category(table, mask):
    ids = table["event_entry"].to_numpy(zero_copy_only=False)[mask]
    min_pair = table["min_pair"].to_numpy(zero_copy_only=False)[mask]
    pi0 = table["pass_pi0"].to_numpy(zero_copy_only=False)[mask]
    eta = table["pass_eta"].to_numpy(zero_copy_only=False)[mask]
    return {"candidates": int(np.sum(mask)), "events": int(len(np.unique(ids))),
            "no_partner_candidates": int(np.sum(np.isinf(min_pair))),
            "pi0_window_partner_candidates": int(np.sum(~pi0)),
            "eta_window_partner_candidates": int(np.sum(~eta)),
            "pi0_or_eta_partner_candidates": int(np.sum(~(pi0 & eta)))}


def add_counts(target, contribution):
    for key, value in contribution.items():
        target[key] = target.get(key, 0) + value


def diphoton_plot(data, output, title):
    colors = {"signal_direct": "#2563a6", "signal_wrong": "#78818b",
              "zbb_nonmatched": "#d97931"}
    labels = {"signal_direct": "Truth-matched Physics", "signal_wrong": "Physics wrong",
              "zbb_nonmatched": "Z→bb nonmatched"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    specs = (("min_pair", (0., 2.5), "Minimum partner-pair mass"),
             ("d_pi0", (0., 0.5), "Distance to π⁰ mass"),
             ("d_eta", (0., 1.), "Distance to η mass"))
    for ax, (name, span, xlabel) in zip(axes.flat, specs):
        edges = np.linspace(*span, 81)
        for category in colors:
            values = data[category][name]
            finite = values[np.isfinite(values)]
            hist = np.histogram(finite, edges)[0] / len(values) if len(values) else np.zeros(80)
            ax.stairs(hist, edges, label=f"{labels[category]} (n={len(values):,})",
                      color=colors[category], linewidth=1.5)
        if name == "min_pair":
            ax.axvspan(0.1349768-0.020, 0.1349768+0.020, color="#5c9bd5", alpha=0.18,
                       label="π⁰ window")
            ax.axvspan(0.547862-0.050, 0.547862+0.050, color="#d6a567", alpha=0.18,
                       label="η window")
        ax.set(xlabel=diagnostic_axis_label(name),
               ylabel="Fraction of all selected candidates / bin", title=xlabel)
        ax.grid(alpha=0.2)
    axes.flat[0].legend(fontsize=8)
    ax = axes.flat[3]
    categories = list(colors)
    no_partner = [np.mean(np.isinf(data[name]["min_pair"])) if len(data[name]["min_pair"])
                  else 0. for name in categories]
    bars = ax.bar(range(len(categories)), no_partner, color=[colors[name] for name in categories])
    ax.set_xticks(range(len(categories)), ["Direct Physics", "Wrong Physics", "Zbb"], rotation=10)
    for bar, fraction in zip(bars, no_partner):
        shown = f"{fraction:.2%}" if fraction < 0.01 else f"{fraction:.1%}"
        ax.text(bar.get_x()+bar.get_width()/2, fraction+0.008, shown,
                ha="center", fontsize=9)
    ax.set(ylabel="Fraction of selected candidates", title="No eligible partner photon",
           ylim=(0, max(no_partner+[0.05])*1.2))
    fig.suptitle(title + "\nCandidate γ paired with same-hemisphere photons (no veto)")
    fig.savefig(output, dpi=160)
    plt.close(fig)


def mass_window_plot(summary, output, chosen_width):
    scan = summary["lambda_scan"]
    widths = sorted(float(width) for width in scan)
    rows = []
    signal_den = scan[str(int(max(widths)))]["signal"]["after_lambda"]["direct_candidates"]
    zbb_den = scan[str(int(max(widths)))]["zbb"]["after_lambda"]["background_candidates"]
    for width in widths:
        key = str(int(width)) if width.is_integer() else str(width)
        signal = scan[key]["signal"]["after_lambda"]
        zbb = scan[key]["zbb"]["after_lambda"]
        rows.append({"lambda_half_window_mev": width,
                     "direct_signal_candidates": signal["direct_candidates"],
                     "signal_retention_vs_15mev": signal["direct_candidates"]/signal_den,
                     "zbb_nonmatched_candidates": zbb["background_candidates"],
                     "zbb_retention_vs_15mev": zbb["background_candidates"]/zbb_den})
    with output.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
    ax.plot(widths, [r["signal_retention_vs_15mev"] for r in rows], "o-",
            label="Truth-matched Physics candidates", color="#2563a6")
    ax.plot(widths, [r["zbb_retention_vs_15mev"] for r in rows], "o-",
            label="Z→bb nonmatched candidates", color="#d97931")
    ax.axvline(5., color="#555", linestyle="--", label="Current default ±5 MeV")
    if chosen_width != 5.:
        ax.axvline(chosen_width, color="#6e40a3", linestyle=":",
                   label=f"Study option ±{chosen_width:g} MeV")
    ax.set(xlabel="Λ⁰ mass half-window [MeV]", ylabel="Retention relative to ±15 MeV",
           ylim=(0, 1.05), title="Λ⁰ mass-window scan • same Stage 1 inputs")
    ax.grid(alpha=0.2)
    ax.legend()
    fig.savefig(output, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parent-dir", type=Path, required=True,
                    help="Frozen lambda5_same_hemi_all preparation")
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--lambda-half-window-mev", type=float, default=5.0,
                    help="Offline |m(pπ)-m(Λ⁰)| half-window; Stage 1 allows up to 15 MeV")
    ap.add_argument("--lb-energy-min", type=float, default=9.0)
    ap.add_argument("--allow-pilot", action="store_true",
                    help="Permit capped parent tables for code validation")
    args = ap.parse_args()
    if not 0 < args.lambda_half_window_mev <= 15:
        ap.error("--lambda-half-window-mev must be in (0, 15]")
    summary_path = args.parent_dir / "summary.json"
    summary = json.loads(summary_path.read_text())
    if summary["scenario"] != "lambda5_same_hemi_all":
        raise ValueError("Need a lambda5_same_hemi_all parent")
    if summary["max_output_events_per_file"] is not None and not args.allow_pilot:
        raise ValueError("Capped pilot parent requires --allow-pilot")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    candidate_dir = args.output_dir / "candidates"
    candidate_dir.mkdir(exist_ok=True)
    names = KINEMATICS + RECOIL + DIAGNOSTICS
    for center in CENTERS:
        for cone in CONES:
            for kind in KINDS:
                names.extend((f"{center}_{cone}_{kind}_energy", f"{center}_{cone}_{kind}_p",
                              f"{center}_{cone}_{kind}_n"))
    ratio_names = [f"{center}_{cone}_{kind}_energy_over_gamma_E"
                   for center in CENTERS for cone in CONES for kind in KINDS]
    names.extend(ratio_names)
    names = list(dict.fromkeys(names))
    arrays = {name: {label: [] for label in ("signal_direct", "signal_wrong", "zbb_nonmatched")}
              for name in names}
    diphoton = {label: {name: [] for name in ("min_pair", "d_pi0", "d_eta")}
                for label in ("signal_direct", "signal_wrong", "zbb_nonmatched")}
    counts = {sample: {stage: {} for stage in ("mass_window", "lb_energy")}
              for sample in ("signal", "zbb")}
    category_counts = {label: {} for label in diphoton}
    category_counts_before_energy = {label: {} for label in diphoton}
    invalid_energy = 0
    records = []
    for index, record in enumerate(summary["records"], 1):
        sample = "signal" if record["source_id"] == -1 else "zbb"
        stem = f"{sample}_{record['source_id']}"
        input_path = args.parent_dir / f"{stem}_audit.parquet"
        audit = pq.read_table(input_path)
        fit = audit["pass_fit"].to_numpy(zero_copy_only=False)
        mass = audit["lambda_mass"].to_numpy(zero_copy_only=False)
        mass_keep = fit & np.isfinite(mass) & (np.abs(mass-1.115683)*1000 <= args.lambda_half_window_mev)
        table = audit.filter(pa.array(mass_keep))
        add_counts(counts[sample]["mass_window"], count_category(table, np.ones(table.num_rows, bool)))
        mass_labels = table["truth_matched"].to_numpy(zero_copy_only=False)
        mass_classes = (("signal_direct", mass_labels == 1),
                        ("signal_wrong", mass_labels != 1)) if sample == "signal" else (
                        ("zbb_nonmatched", mass_labels != 1),)
        for category, mask in mass_classes:
            add_counts(category_counts_before_energy[category], count_category(table, mask))
        energy = table["lb_E"].to_numpy(zero_copy_only=False)
        keep = np.isfinite(energy) & (energy >= args.lb_energy_min)
        chosen = table.filter(pa.array(keep))
        chosen, produced_ratios, bad = add_ratios(chosen)
        if produced_ratios != ratio_names:
            raise ValueError("Derived isolation-ratio schema changed")
        invalid_energy += bad
        output_path = candidate_dir / f"{stem}.parquet"
        pq.write_table(chosen, output_path, compression="zstd")
        add_counts(counts[sample]["lb_energy"], count_category(chosen,
                                                                  np.ones(chosen.num_rows, bool)))
        labels = chosen["truth_matched"].to_numpy(zero_copy_only=False)
        classes = (("signal_direct", labels == 1), ("signal_wrong", labels != 1)) \
            if sample == "signal" else (("zbb_nonmatched", labels != 1),)
        for category, mask in classes:
            add_counts(category_counts[category], count_category(chosen, mask))
            for name in names:
                arrays[name][category].append(chosen[name].to_numpy(zero_copy_only=False)[mask])
            for name in diphoton[category]:
                diphoton[category][name].append(chosen[name].to_numpy(zero_copy_only=False)[mask])
        records.append({"source_id": record["source_id"], "input": str(input_path),
                        "output": str(output_path), "mass_window_candidates": table.num_rows,
                        "lb_energy_candidates": chosen.num_rows,
                        "events_processed": record["events_processed"]})
        if index % 25 == 0 or index == len(summary["records"]):
            print(f"Studied {index}/{len(summary['records'])} source tables", flush=True)
    arrays = {name: {label: np.concatenate(parts) for label, parts in groups.items()}
              for name, groups in arrays.items()}
    diphoton = {label: {name: np.concatenate(parts) for name, parts in groups.items()}
                for label, groups in diphoton.items()}
    for category, values in category_counts.items():
        denominator = category_counts_before_energy[category]["candidates"]
        values["conditional_candidate_retention_vs_mass_window"] = (
            values["candidates"] / denominator if denominator else None)
    plots = args.output_dir / "plots"
    plots.mkdir(exist_ok=True)
    zbb_events = summary["events_processed"]["zbb"]
    sample_note = (f"{zbb_events/1e6:.1f}M processed events" if zbb_events is not None
                   else "capped pilot; processed-event denominator unavailable")
    title = (f"v3 Stage 1 • Λ⁰ ±{args.lambda_half_window_mev:g} MeV • "
             f"Λb E ≥ {args.lb_energy_min:g} GeV • no photon veto"
             f"\n{len(summary['zbb_chunk_ids'])} Zbb chunks, {sample_note}")
    def plot(names_to_show, stem, description):
        subset = {name: (arrays[name]["signal_direct"], arrays[name]["zbb_nonmatched"])
                  for name in names_to_show}
        wrong = {name: arrays[name]["signal_wrong"] for name in names_to_show}
        plot_group(names_to_show, subset, wrong, plots / f"{stem}.png", title+" • "+description)
    plot(KINEMATICS, "kinematics", "reconstructed kinematics")
    plot(RECOIL, "recoil", "event balance and thrust")
    plot(DIAGNOSTICS, "selection", "selection diagnostics")
    for center in CENTERS:
        for cone in CONES:
            group = [f"{center}_{cone}_{kind}_{metric}" for kind in KINDS
                     for metric in ("energy", "p", "n")]
            plot(group, f"{center}_{cone}", f"{center} {cone} activity")
    diphoton_plot(diphoton, plots / "diphoton_min_and_veto_windows.png", title)
    mass_window_plot(summary, plots / "lambda_mass_window_scan.png",
                     args.lambda_half_window_mev)
    cut_rows = []
    for name in names:
        if name in DIAGNOSTICS:
            continue
        direct = arrays[name]["signal_direct"]
        zbb = arrays[name]["zbb_nonmatched"]
        result = best_cut(direct, zbb, 0.99)
        if result:
            cut_rows.append({"variable": name, "signal_n": len(direct), "zbb_n": len(zbb),
                             **result})
    cut_rows.sort(key=lambda row: row["zbb_candidate_retention"])
    with (args.output_dir / "single_variable_cut_scan.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(cut_rows[0]))
        writer.writeheader()
        writer.writerows(cut_rows)
    manifest = {"command": sys.argv, "script_sha256": digest(Path(__file__)),
                "parent_summary": str(summary_path), "parent_summary_sha256": digest(summary_path),
                "parent_config": summary["config"], "parent_config_sha256": summary["config_sha256"],
                "study_config_current_sha256": digest(Path(summary["config"])),
                "zbb_catalog": summary["zbb_catalog"], "zbb_catalog_sha256": summary["zbb_catalog_sha256"],
                "stage1_config": summary["stage1_config"],
                "fccanalyses_revision": summary["fccanalyses_revision"],
                "processed_events": summary["events_processed"],
                "selection": {"lambda_half_window_mev": args.lambda_half_window_mev,
                              "lb_E_min_gev_inclusive": args.lb_energy_min,
                              "photon_veto": "none", "partner_definition": "same_hemi_all"},
                "counts": counts, "category_counts_after_energy_cut": category_counts,
                "category_counts_before_energy_cut": category_counts_before_energy,
                "invalid_gamma_E_for_added_ratios": invalid_energy,
                "derived_ratio_columns": ratio_names, "candidate_tables": records,
                "cut_scan": "one reconstructed scalar bound per variable, >=99% direct-signal candidate retention on this same selected sample",
                "note": "Both candidate tables and baseline audit are preserved; truth labels are diagnostics only. The energy threshold is a named study scenario, not the default."}
    (args.output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"counts": counts, "category_counts_after_energy_cut": category_counts}, indent=2))


if __name__ == "__main__":
    main()
