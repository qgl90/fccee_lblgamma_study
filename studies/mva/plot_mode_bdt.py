#!/usr/bin/env python3
"""Figures for the per-mode BDTs (studies/mva/train_mode_bdt.py): test-sample score distributions
(truth-matched signal vs Zbb candidates) and the Zbb candidate mass before/after score cuts.

Usage: myenv/bin/python studies/mva/plot_mode_bdt.py --model-dir <training out dir> --mode <mode> --out <png>
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

TITLE = {"mumu": r"$B_{s,d}\to\mu\mu\gamma$", "kst": r"$B\to K^{*0}\gamma$", "gg": r"$B_{s,d}\to\gamma\gamma$"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", required=True, type=Path)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    summ = json.loads((a.model_dir / "training_summary.json").read_text())
    te = pd.read_parquet(a.model_dir / "scores_test.parquet")
    mass = [c for c in te.columns if c.endswith("_mass")][0]
    s, b = te[te.label == 1], te[te.label == 0]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    bins = np.linspace(0, 1, 51)
    ax[0].hist(s.score, bins, histtype="step", density=True, lw=1.5, label=f"signal (truth-matched), {len(s):,}")
    ax[0].hist(b.score, bins, histtype="step", density=True, lw=1.5, label=f"Z$\\to b\\bar b$ candidates, {len(b):,}")
    ax[0].set_yscale("log"); ax[0].set_xlabel("BDT score"); ax[0].set_ylabel("normalised")
    ax[0].axvline(0.05, color="gray", ls=":", lw=1)
    ax[0].set_title(f"{TITLE.get(a.mode, a.mode)}: test sample, AUC {summ['auc']['test']:.5f}", fontsize=10)
    ax[0].legend(fontsize=8, loc="upper center")
    edges = np.array(summ["mass_sculpting"]["edges"])
    for key, lab in (("all", "all"), ("score>0.4", "score > 0.4"), ("score>0.9", "score > 0.9")):
        h = np.array(summ["mass_sculpting"][key], float)
        n = h.sum()
        ax[1].stairs(h / max(1, n), edges, lw=1.5, label=f"Z$\\to b\\bar b$, {lab} ({int(n):,})")
    sm = s[mass][(s[mass] > edges[0]) & (s[mass] < edges[-1])]
    hs = np.histogram(sm, edges)[0]
    ax[1].stairs(hs / max(1, hs.sum()) * 0.25, edges, color="k", ls="--", lw=1, label="signal shape (scaled)")
    ax[1].set_xlabel(f"{mass} [GeV]"); ax[1].set_ylabel("fraction per bin")
    ax[1].set_title("mass sculpting check (test sample)", fontsize=10); ax[1].legend(fontsize=8)
    fig.tight_layout(); Path(a.out).parent.mkdir(parents=True, exist_ok=True); fig.savefig(a.out, dpi=130)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
