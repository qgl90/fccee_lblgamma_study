#!/usr/bin/env python3
"""Compare same-hemisphere activity-energy/photon-energy isolation ratios."""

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


CONES = ("R02", "R03", "R05", "R07", "R10", "R20")
KINDS = ("all", "charged", "neutral")
CENTERS = ("iso", "lambda0_iso")


def ratio_name(center, cone, kind):
    return f"{center}_{cone}_{kind}_energy_over_gamma_E"


def event_keys(source_id, event_entry):
    return (source_id.astype(np.int64) + 2) * (1 << 32) + event_entry.astype(np.int64)


def threshold(signal, retention, direction):
    usable = signal[np.isfinite(signal) & (signal > -998)]
    allowed = int(np.floor((1-retention)*len(signal) + 1e-9))
    allowed -= len(signal)-len(usable)
    if allowed < 0 or not len(usable):
        return None
    ordered = np.sort(usable)
    return float(ordered[allowed] if direction == "min" else ordered[len(ordered)-allowed-1])


def passed(values, direction, bound):
    valid = np.isfinite(values) & (values > -998)
    return valid & ((values >= bound) if direction == "min" else (values <= bound))


def plot_ratios(names, data, output, title):
    for start in range(0, len(names), 9):
        page = names[start:start+9]
        columns = 2 if len(page) <= 4 else 3
        rows = (len(page) + columns - 1) // columns
        fig, axes = plt.subplots(rows, columns, figsize=(5*columns, 3.3*rows+0.7),
                                 constrained_layout=True)
        axes = np.atleast_1d(axes).ravel()
        for ax, name in zip(axes, page):
            values = [np.log10(1+data[label][name]) for label in ("signal", "zbb", "wrong")]
            values = [v[np.isfinite(v)] for v in values]
            together = np.concatenate(values[:2])
            high = float(np.quantile(together, 0.998)) if len(together) else 1.
            edges = np.linspace(0., max(high, 0.05), 51)
            for v, label, color in zip(values,
                                       ("Truth-matched Physics", "Z→bb nonmatched",
                                        "Physics wrong combinations"),
                                       ("#2563a6", "#d97931", "#78818b")):
                if len(v):
                    ax.stairs(np.histogram(v, edges)[0]/len(v), edges,
                              label=f"{label} (n={len(v):,})", color=color, linewidth=1.4)
            ax.set(title=name.replace("_energy_over_gamma_E", " ΣE/Eγ").replace("_", " "),
                   xlabel="log₁₀(1 + ΣE / Eγ)", ylabel="Fraction within category / bin")
            ax.grid(alpha=0.2)
        for ax in axes[len(page):]:
            ax.axis("off")
        axes[0].legend(fontsize=8)
        fig.suptitle(title + f" • page {start//9+1}")
        fig.savefig(output.parent / f"{output.stem}_{start//9+1}.png", dpi=150)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference-dir", type=Path, required=True,
                    help="Directory of already selected candidate Parquets")
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--retentions", type=float, nargs="+", default=[0.99, 0.95])
    ap.add_argument("--selection-label", default="Λ ±5 MeV + same-hemisphere π⁰ veto",
                    help="Descriptive title for the already selected input")
    args = ap.parse_args()
    if any(not 0 < x < 1 for x in args.retentions):
        ap.error("Retentions must lie between 0 and 1")
    signal_file = args.reference_dir / "signal_-1.parquet"
    zbb_files = sorted(args.reference_dir.glob("zbb_*.parquet"))
    if not signal_file.exists() or not zbb_files:
        ap.error("Need a completed v3 candidate-reference directory")
    ratio_sources = {ratio_name(center, cone, kind): f"{center}_{cone}_{kind}_energy"
                     for center in CENTERS for cone in CONES for kind in KINDS}
    comparators = ("gamma_E", *(f"iso_{cone}_all_energy" for cone in CONES),
                   "iso_R03_charged_energy", "iso_R03_neutral_energy",
                   "iso_R05_charged_energy", "iso_R05_neutral_energy",
                   "lambda0_iso_R05_all_energy")
    columns = ["event_entry", "source_id", "truth_matched", "gamma_E",
               *sorted(set(ratio_sources.values())), *[x for x in comparators if x != "gamma_E"]]
    columns = list(dict.fromkeys(columns))
    names = list(ratio_sources) + list(comparators)
    data = {label: {name: [] for name in names} for label in ("signal", "wrong", "zbb")}
    keys = {label: [] for label in data}
    invalid_gamma = {label: 0 for label in data}
    for path in [signal_file, *zbb_files]:
        table = pq.read_table(path, columns=columns)
        label = table["truth_matched"].to_numpy(zero_copy_only=False)
        energy = table["gamma_E"].to_numpy(zero_copy_only=False).astype(np.float64)
        valid_energy = np.isfinite(energy) & (energy > 0)
        item_keys = event_keys(table["source_id"].to_numpy(zero_copy_only=False),
                               table["event_entry"].to_numpy(zero_copy_only=False))
        classes = (("signal", label == 1), ("wrong", label != 1)) if path == signal_file else \
                  (("zbb", label != 1),)
        for category, mask in classes:
            keys[category].append(item_keys[mask])
            invalid_gamma[category] += int(np.sum(mask & ~valid_energy))
            data[category]["gamma_E"].append(energy[mask])
        for name, source in ratio_sources.items():
            numerator = table[source].to_numpy(zero_copy_only=False).astype(np.float64)
            quotient = np.divide(numerator, energy, out=np.full(len(energy), np.nan),
                                 where=valid_energy)
            for category, mask in classes:
                data[category][name].append(quotient[mask])
        for name in comparators:
            if name == "gamma_E":
                continue
            values = table[name].to_numpy(zero_copy_only=False).astype(np.float64)
            for category, mask in classes:
                data[category][name].append(values[mask])
    data = {label: {name: np.concatenate(parts) for name, parts in values.items()}
            for label, values in data.items()}
    keys = {label: np.concatenate(parts) for label, parts in keys.items()}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for retention in args.retentions:
        for name in names:
            direction = "min" if name == "gamma_E" else "max"
            bound = threshold(data["signal"][name], retention, direction)
            if bound is None:
                continue
            signal_pass = passed(data["signal"][name], direction, bound)
            zbb_pass = passed(data["zbb"][name], direction, bound)
            rows.append({"target_signal_retention": retention, "variable": name,
                         "direction": direction, "threshold": bound,
                         "signal_candidates": len(signal_pass),
                         "signal_candidate_retention": float(np.mean(signal_pass)),
                         "signal_event_retention": len(np.unique(keys["signal"][signal_pass])) /
                         len(np.unique(keys["signal"])),
                         "zbb_candidates": len(zbb_pass),
                         "zbb_candidate_retention": float(np.mean(zbb_pass)),
                         "zbb_event_retention": len(np.unique(keys["zbb"][zbb_pass])) /
                         len(np.unique(keys["zbb"]))})
    rows.sort(key=lambda x: (x["target_signal_retention"]*-1, x["zbb_candidate_retention"]))
    with (args.output_dir / "isolation_working_points.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    title = f"v3 Stage 1 • {args.selection_label} • energy activity / candidate photon E"
    for center in CENTERS:
        plot_ratios([name for name in ratio_sources if name.startswith(center+"_")], data,
                    args.output_dir / f"{center}_ratios.png", title)
    focus = ["iso_R05_all_energy_over_gamma_E", "iso_R05_charged_energy_over_gamma_E",
             "iso_R05_neutral_energy_over_gamma_E", "lambda0_iso_R05_all_energy_over_gamma_E"]
    plot_ratios(focus, data, args.output_dir / "focus_ratios.png", title)
    fig, axes = plt.subplots(1, len(args.retentions), figsize=(6*len(args.retentions), 4.6),
                             constrained_layout=True)
    axes = np.atleast_1d(axes)
    for ax, retention in zip(axes, args.retentions):
        labels = ("R03 ratio", "R03 energy", "R05 ratio", "R05 energy")
        variables = ("iso_R03_all_energy_over_gamma_E", "iso_R03_all_energy",
                     "iso_R05_all_energy_over_gamma_E", "iso_R05_all_energy")
        points = [next(row for row in rows if row["target_signal_retention"] == retention
                       and row["variable"] == variable) for variable in variables]
        bars = ax.barh(np.arange(4), [row["zbb_candidate_retention"] for row in points],
                       color=["#2563a6", "#aeb5bb", "#2563a6", "#aeb5bb"])
        ax.set(yticks=np.arange(4), yticklabels=labels, xlim=(0, 1),
               xlabel="Z→bb candidate retention", title=f"Signal retention ≥ {retention:.0%}")
        ax.invert_yaxis()
        ax.grid(axis="x", alpha=0.2)
        for bar, row in zip(bars, points):
            ax.text(bar.get_width()+0.015, bar.get_y()+bar.get_height()/2,
                    f"{row['zbb_candidate_retention']:.1%}", va="center", fontsize=9)
    fig.suptitle(f"{args.selection_label}: same-hemisphere all-activity ΣE versus ΣE / Eγ")
    fig.savefig(args.output_dir / "ratio_vs_raw_retention.png", dpi=160)
    plt.close(fig)
    manifest = {"command": sys.argv, "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "reference_dir": str(args.reference_dir), "selection_label": args.selection_label,
                "signal_file": str(signal_file),
                "zbb_files": [str(p) for p in zbb_files],
                "definitions": "new same-hemisphere, candidate-removed scalar energy sum / candidate gamma_E; valid gamma_E > 0",
                "categories": {label: {"candidates": len(keys[label]),
                                       "events": len(np.unique(keys[label])),
                                       "invalid_gamma_E": invalid_gamma[label]}
                               for label in data},
                "note": "Single-variable thresholds are derived and evaluated on the same selected candidates; exploratory only."}
    (args.output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"categories": manifest["categories"],
                      "top_99_percent": [x for x in rows if x["target_signal_retention"] == 0.99][:12]},
                     indent=2))


if __name__ == "__main__":
    main()
