#!/usr/bin/env python3
"""Plot the completed gg_zbb_filtered campaign from candidates.parquet + summary."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


CLASS_COLORS = {
    "misid_or_unmatched": "#b26a00",
    "direct_bb": "#7b3294",
    "radiative_b_neutral": "#1b7837",
    "radiative_b_other": "#66c2a5",
    "charm_neutral": "#4c78a8",
    "charm_combinatorial": "#9ecae9",
    "light_combinatorial": "#e45756",
    "pi0pi0": "#f58518",
    "pi0eta": "#ecca2c",
    "etaeta": "#54a24b",
    "neutral_other": "#bab0ac",
    "b_combinatorial": "#8c6d31",
    "other": "#999999",
}
CUTS = [0.4, 0.999, 0.9995, 0.9998, 0.9999, 0.99995]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parquet", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, default=Path(__file__).parent / "figures")
    args = ap.parse_args()
    df = pd.read_parquet(args.parquet)
    summary = json.loads(args.summary.read_text())
    args.outdir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.2), layout="constrained")
    # 1. campaign funnel
    tight = summary["mass_windows"]["tight_5p179_5p467"]["cuts"]
    fit = summary["mass_windows"]["fit_4p6_6p0"]["cuts"]
    labels = ["attempts", "truth\nretained", "reconstructed\ncandidates", "fit window\nBDT>0.9995", "tight window\nBDT>0.9995"]
    vals = [summary["attempts"], summary["retained"], summary["candidates"],
            fit["0.9995"], tight["0.9995"]]
    bars = axes[0, 0].bar(range(len(vals)), vals, color=["#999999", "#4c78a8", "#4c78a8", "#7b3294", "#b26a00"])
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_xticks(range(len(labels)), labels, fontsize=8)
    axes[0, 0].set_ylabel("entries")
    axes[0, 0].set_title("Completed 10x filtered Z->bb campaign funnel")
    for b, v in zip(bars, vals):
        axes[0, 0].text(b.get_x() + b.get_width() / 2, v * 1.25, f"{v:,}", ha="center", fontsize=8)
    axes[0, 0].set_ylim(1e2, max(vals) * 8)
    axes[0, 0].grid(axis="y", alpha=0.25, which="both")

    # 2. score distribution above cuts for fit/tight windows
    for lo, hi, lab, col in [(4.6, 6.0, "fit 4.6-6.0", "#4c78a8"), (5.179, 5.467, "tight 5.179-5.467", "#b26a00")]:
        w = df[(df.mass_gev >= lo) & (df.mass_gev <= hi)]
        counts = [int((w.score > c).sum()) for c in CUTS]
        axes[0, 1].plot(range(len(CUTS)), counts, marker="o", color=col, label=lab)
        for i, n in enumerate(counts):
            axes[0, 1].text(i, n * 1.2, f"{n}", ha="center", fontsize=7, color=col)
    axes[0, 1].set_yscale("log")
    axes[0, 1].set_xticks(range(len(CUTS)), [f">{c:g}" for c in CUTS], rotation=25, ha="right", fontsize=8)
    axes[0, 1].set_ylabel("candidates above BDT cut")
    axes[0, 1].set_title("Surviving candidates versus BDT cut")
    axes[0, 1].legend(fontsize=8)
    axes[0, 1].grid(alpha=0.25, which="both")

    # 3. tight-window mass by ancestry at BDT>0.9995
    w = df[(df.mass_gev >= 5.179) & (df.mass_gev <= 5.467) & (df.score > 0.9995)]
    main_classes = ["misid_or_unmatched", "direct_bb", "radiative_b_neutral", "radiative_b_other"]
    bins = np.linspace(5.179, 5.467, 25)
    bottom = np.zeros(len(bins) - 1)
    for cls in main_classes:
        h, _ = np.histogram(w[w.ancestry_class == cls].mass_gev, bins=bins)
        axes[1, 0].bar(bins[:-1], h, width=np.diff(bins), bottom=bottom,
                       align="edge", color=CLASS_COLORS[cls], label=cls)
        bottom += h
    rest = w[~w.ancestry_class.isin(main_classes)]
    h, _ = np.histogram(rest.mass_gev, bins=bins)
    axes[1, 0].bar(bins[:-1], h, width=np.diff(bins), bottom=bottom, align="edge",
                   color="#999999", label="other")
    axes[1, 0].axvline(5.279, color="black", ls="--", lw=0.9)
    axes[1, 0].axvline(5.367, color="black", ls=":", lw=0.9)
    axes[1, 0].set_xlabel("reconstructed diphoton mass [GeV]")
    axes[1, 0].set_ylabel("candidates")
    axes[1, 0].set_title("Tight-window survivors (BDT > 0.9995) by truth ancestry")
    axes[1, 0].legend(fontsize=7)
    axes[1, 0].grid(axis="y", alpha=0.25)

    # 4. tight-window truth fractions versus cut
    fractions = {c: [] for c in main_classes + ["other"]}
    for c in CUTS:
        wc = df[(df.mass_gev >= 5.179) & (df.mass_gev <= 5.467) & (df.score > c)]
        n = max(len(wc), 1)
        for cls in main_classes:
            fractions[cls].append((wc.ancestry_class == cls).sum() / n)
        fractions["other"].append((~wc.ancestry_class.isin(main_classes)).sum() / n)
    x = np.arange(len(CUTS))
    bottom = np.zeros(len(CUTS))
    for cls in main_classes + ["other"]:
        col = CLASS_COLORS.get(cls, "#999999")
        axes[1, 1].bar(x, fractions[cls], bottom=bottom, color=col, label=cls)
        bottom += np.asarray(fractions[cls])
    axes[1, 1].set_xticks(x, [f">{c:g}" for c in CUTS], rotation=25, ha="right", fontsize=8)
    axes[1, 1].set_ylabel("fraction in tight window")
    axes[1, 1].set_title("Tight-window truth composition versus BDT cut")
    axes[1, 1].legend(fontsize=7, ncol=2)
    axes[1, 1].set_ylim(0, 1)
    axes[1, 1].grid(axis="y", alpha=0.25)

    fig.suptitle("gg_zbb_filtered_20261218: 4.4 billion Z->bb attempts, 220/220 chunks", fontsize=12)
    out = args.outdir / "gg_zbb_filtered_campaign_20261218.png"
    fig.savefig(out, dpi=170)
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
