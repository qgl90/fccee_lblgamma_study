#!/usr/bin/env python3
"""Rank saved reconstructed v3 variables after a named offline selection."""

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
from sklearn.metrics import roc_auc_score
import v3_plot_style  # noqa: F401 - activates mplhep LHCb style


BASE = ("lb_E", "lb_p", "gamma_E", "lambda_p", "proton_p", "pion_p",
        "lambda_flight_xyz_sig", "proton_d0sig", "pion_d0sig",
        "lambda_vertex_chi2", "lb_thrust_cos", "lb_thrust_abs_cos", "z_partial_deltaE",
        "z_partial_deltaP", "z_full_deltaE", "z_full_deltaP",
        "d_pi0", "d_eta", "min_pair")
CONES = ("R02", "R03", "R05")
CENTERS = ("iso", "lambda0_iso")
ACTIVITY = tuple(f"{center}_{cone}_{suffix}" for center in CENTERS
                 for cone in CONES for suffix in (
                     "all_energy_over_gamma_E", "charged_n", "neutral_n",
                     "charged_absd0_min", "charged_absd0_max", "charged_n_d0"))
VARIABLES = BASE + ACTIVITY


def plot_activity(sig, bkg, output):
    specs = (
        ("iso_R03_all_energy_over_gamma_E", "Photon R03 ΣE/Eγ", "linear"),
        ("iso_R05_charged_n", "Photon R05 charged multiplicity", "count"),
        ("iso_R03_neutral_n", "Photon R03 neutral multiplicity", "count"),
        ("lambda0_iso_R05_charged_absd0_max", "Λ⁰ R05 max charged |d0|", "log"),
        ("d_pi0", "Nearest π⁰ mass distance", "linear"),
        ("lb_thrust_abs_cos", "|cos(Λb, thrust axis)|", "linear"),
    )
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
    for ax, (name, title, mode) in zip(axes.flat, specs):
        sources = (sig[name], bkg[name])
        valid = [np.isfinite(x) & (x > -998.) for x in sources]
        values = [x[mask] for x, mask in zip(sources, valid)]
        if mode == "count":
            edges = np.arange(-.5, 12.5, 1.)
        elif mode == "log":
            values = [np.log10(1+x) for x in values]
            edges = np.linspace(0., min(2.5, max(np.quantile(x, .995) for x in values)), 50)
        else:
            high = min(2.5, max(np.quantile(x, .995) for x in values))
            edges = np.linspace(0., high, 50)
        for x, all_values, label, color in zip(values, sources,
                                                ("Truth-matched Physics", "Z→bb nonmatched"),
                                                ("#2563a6", "#d97931")):
            ax.stairs(np.histogram(x, edges)[0]/len(all_values), edges,
                      label=f"{label} ({len(all_values):,})", color=color, linewidth=1.5)
        missing = [1-np.mean(mask) for mask in valid]
        subtitle = (f"\nMissing S/B: {missing[0]:.1%} / {missing[1]:.1%}"
                    if max(missing) > 0 else "")
        ax.set(xlabel=("log₁₀(1 + |d0| / mm)" if mode == "log" else
                       "Objects" if mode == "count" else
                       "GeV" if name == "d_pi0" else "Value"),
               ylabel="Fraction of all candidates / bin")
        ax.set_title(title+subtitle, fontsize=10)
        ax.grid(alpha=.2)
    axes.flat[0].legend(fontsize=8)
    fig.suptitle("v3 Physics versus Zbb • Λ⁰ ±12.5 MeV, Λb E≥10.5 GeV • "
                 "same-hemisphere activity • no photon veto")
    fig.savefig(output, dpi=160)
    plt.close(fig)


def collect(paths, variables, truth_label):
    data = {name: [] for name in variables}
    for path in paths:
        inputs = [name for name in variables if name != "lb_thrust_abs_cos"]
        table = pq.read_table(path, columns=["truth_matched", *inputs])
        truth = table["truth_matched"].to_numpy(zero_copy_only=False) == 1
        keep = truth if truth_label else ~truth
        for name in variables:
            source = "lb_thrust_cos" if name == "lb_thrust_abs_cos" else name
            values = table[source].to_numpy(zero_copy_only=False)[keep]
            data[name].append(np.where(values > -998., np.abs(values), np.nan)
                              if name == "lb_thrust_abs_cos" else values)
    return {name: np.concatenate(parts).astype(np.float64)
            for name, parts in data.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference-dir", type=Path, required=True,
                    help="Full-column candidate/ directory after the proposed offline cuts")
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    signal = args.reference_dir / "signal_-1.parquet"
    zbb = sorted(args.reference_dir.glob("zbb_*.parquet"))
    if not signal.is_file() or not zbb:
        ap.error("Need signal_-1.parquet and Zbb candidate shards")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    sig = collect([signal], VARIABLES, True)
    bkg = collect(zbb, VARIABLES, False)
    rows = []
    for name in VARIABLES:
        s, b = sig[name], bkg[name]
        good_s = np.isfinite(s) & (s > -998.)
        good_b = np.isfinite(b) & (b > -998.)
        x = np.concatenate((s[good_s], b[good_b]))
        y = np.r_[np.ones(good_s.sum(), dtype=np.int8),
                  np.zeros(good_b.sum(), dtype=np.int8)]
        auc = roc_auc_score(y, x) if good_s.any() and good_b.any() and len(np.unique(x)) > 1 else np.nan
        rows.append({"variable": name, "signal_candidates": len(s),
                     "zbb_candidates": len(b),
                     "signal_valid_fraction": float(np.mean(good_s)),
                     "zbb_valid_fraction": float(np.mean(good_b)),
                     "signal_median_valid": float(np.median(s[good_s])) if good_s.any() else None,
                     "zbb_median_valid": float(np.median(b[good_b])) if good_b.any() else None,
                     "finite_value_auc": float(auc),
                     "finite_value_separation": float(max(auc, 1-auc)) if np.isfinite(auc) else None})
    rows.sort(key=lambda row: row["finite_value_separation"] or 0, reverse=True)
    plot_activity(sig, bkg, args.output_dir / "activity_feature_proposal.png")
    with (args.output_dir / "feature_candidates.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (args.output_dir / "manifest.json").write_text(json.dumps({
        "command": sys.argv,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "reference_dir": str(args.reference_dir), "signal": str(signal),
        "zbb_shards": [str(p) for p in zbb], "variables": list(VARIABLES),
        "normalization": "one row per candidate; signal truth-matched, Zbb nonmatched",
        "auc": "single scalar, finite candidates only; missing fractions reported separately",
        "note": "Exploratory same-sample ranking; correlated variables and mass sculpting need held-out BDT validation."}, indent=2) + "\n")
    print(json.dumps(rows[:20], indent=2))


if __name__ == "__main__":
    main()
