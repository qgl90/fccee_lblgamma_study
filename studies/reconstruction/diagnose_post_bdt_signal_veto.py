#!/usr/bin/env python3
"""Explain the 1 GeV diphoton-veto loss on fixed-BDT direct signal.

The raw all-photon and selected same-hemisphere pair lists are joined by
original event and candidate slot. The latter is diagnostic only here.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq


def valid_masses(values):
    return np.asarray([x for x in values if x is not None and np.isfinite(x) and x >= 0],
                      dtype=float)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scored-signal", type=Path, required=True)
    ap.add_argument("--flat-signal", type=Path, required=True)
    ap.add_argument("--projection", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    projection = json.loads(args.projection.read_text())
    cut = projection["validation_choice"]["score"]
    scored = pq.read_table(args.scored_signal, columns=[
        "event_entry", "candidate_slot", "truth_matched", "bdt_score",
        "min_pair", "pass_eta"]).to_pandas()
    scored = scored.loc[(scored.truth_matched == 1) & (scored.bdt_score >= cut)]
    flat = pq.read_table(args.flat_signal, columns=[
        "event_entry", "candidate_slot", "gamma_combo_other_gamma_mass",
        "same_hemisphere_diphoton_masses_gev"]).to_pandas()
    joined = scored.merge(flat, on=["event_entry", "candidate_slot"], how="left",
                          validate="one_to_one", indicator=True)
    if not (joined._merge == "both").all():
        raise ValueError("Some scored candidates do not match the flat pair-list table")
    raw = [valid_masses(values) for values in joined.gamma_combo_other_gamma_mass]
    hemi = [valid_masses(values) for values in joined.same_hemisphere_diphoton_masses_gev]
    raw_min = np.array([m.min() if len(m) else np.inf for m in raw])
    hemi_min = np.array([m.min() if len(m) else np.inf for m in hemi])
    saved_min = joined.min_pair.to_numpy()
    if not np.allclose(raw_min[np.isfinite(raw_min)], saved_min[np.isfinite(raw_min)],
                       rtol=1e-5, atol=1e-5):
        raise ValueError("Saved raw minimum pair mass differs from recomputed pair list")
    eta_pass = joined.pass_eta.to_numpy()
    rejected = raw_min < 1
    edges = [0, .2, .4, .5, .6, .8, 1, 1.5, 2, np.inf]
    labels = [f"[{lo:g}, {hi:g})" for lo, hi in zip(edges[:-1], edges[1:])]
    result = {
        "fixed_bdt_cut": cut,
        "direct_signal_post_pi0_and_bdt": len(joined),
        "raw_all_type22": {
            "no_partner": int(np.isinf(raw_min).sum()),
            "partner_count_median": float(np.median([len(m) for m in raw])),
            "partner_count_p90": float(np.quantile([len(m) for m in raw], .9)),
            "min_mass_bins_gev": {label: int(((raw_min >= lo) & (raw_min < hi)).sum())
                                  for label, lo, hi in zip(labels, edges[:-1], edges[1:])},
            "vetoed_below_1_gev": int(rejected.sum()),
            "vetoed_below_1_gev_in_eta_window": int((rejected & ~eta_pass).sum()),
            "vetoed_below_1_gev_outside_eta_window": int((rejected & eta_pass).sum()),
            "survive_min_mass_ge_1_gev": int((~rejected).sum()),
        },
        "selected_same_hemisphere_diagnostic": {
            "no_partner": int(np.isinf(hemi_min).sum()),
            "partner_count_median": float(np.median([len(m) for m in hemi])),
            "vetoed_below_1_gev": int((hemi_min < 1).sum()),
            "survive_min_mass_ge_1_gev": int((hemi_min >= 1).sum()),
        },
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "signal_pair_diagnosis.json").write_text(json.dumps(result, indent=2) + "\n")
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    edges_plot = np.linspace(0, 2, 81)
    for values, label, color in ((raw_min, f"All raw type-22 ({np.isinf(raw_min).sum():,} no partner)", "#c44e52"),
                                  (hemi_min, f"Selected same hemisphere ({np.isinf(hemi_min).sum():,} no partner)", "#2769a8")):
        counts, _ = np.histogram(values[np.isfinite(values)], edges_plot)
        axes[0].stairs(counts, edges_plot, lw=2, color=color, label=label)
    axes[0].axvline(1, color="black", ls="--", label="1 GeV requirement")
    axes[0].set(xlabel="Minimum candidate-photon pair mass [GeV]",
                ylabel="Direct signal candidates / bin",
                title="Different partner definitions")
    axes[0].legend(frameon=False, fontsize=8)
    thresholds = np.linspace(0, 2, 81)
    axes[1].plot(thresholds, [(raw_min >= t).mean() for t in thresholds],
                 color="#c44e52", lw=2, label="All raw type-22")
    axes[1].plot(thresholds, [(hemi_min >= t).mean() for t in thresholds],
                 color="#2769a8", lw=2, label="Selected same hemisphere")
    axes[1].axvline(1, color="black", ls="--")
    axes[1].set(xlabel="Require every pair mass ≥ threshold [GeV]",
                ylabel="Fraction of fixed-BDT direct signal retained",
                ylim=(0, 1.02), title="Signal retention versus threshold")
    axes[1].legend(frameon=False, fontsize=8)
    for ax in axes:
        ax.grid(alpha=.2)
    fig.suptitle(f"Why the 1 GeV veto loses signal | {len(joined):,} direct candidates "
                 f"after π⁰ veto and BDT ≥ {cut:.5f}", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, .93))
    fig.savefig(args.output_dir / "signal_min_pair_diagnosis.png", dpi=180)
    plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
