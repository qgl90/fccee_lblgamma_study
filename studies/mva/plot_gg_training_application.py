#!/usr/bin/env python3
"""Plot the gamma-gamma BDT training sample and the all-flavour application sample.

The classifier was trained on signal + central Zbb only.  Zcc, Zss and Zud are
present in the cache only because the same model is later applied to them; they
were never training inputs.  This figure keeps that distinction explicit.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CUTS = (0.4, 0.9, 0.99, 0.999, 0.9999, 0.99995)
Z = ("zcc", "zss", "zud")


def load(path):
    return pd.read_parquet(path, columns=["sample", "kind", "score", "truth"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", default="/tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg/scores_test.parquet")
    ap.add_argument("--cands", default="/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet")
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()

    test = pd.read_parquet(a.scores, columns=["sample", "label", "score"])
    sig = test.loc[test.label == 1, "score"].to_numpy()
    zbb = test.loc[test.label == 0, "score"].to_numpy()
    cache = load(a.cands)
    app_sig = cache.loc[(cache["sample"].isin(("bd2gammagamma", "bs2gammagamma"))) & (cache["truth"] == 1), "score"].to_numpy()
    app_zbb = cache.loc[cache["sample"] == "zbb", "score"].to_numpy()
    light = {f: cache.loc[cache["sample"] == f, "score"].to_numpy() for f in Z}

    bins = np.linspace(0.0, 1.0, 51)
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.2))
    ax[0].hist(sig, bins, histtype="step", density=True, lw=1.6, color="black",
               label=f"signal test, {len(sig):,}")
    ax[0].hist(zbb, bins, histtype="step", density=True, lw=1.6, ls="--",
               label=f"Z$\\to b\\bar b$ test (training class), {len(zbb):,}")
    for f, c in zip(Z, ("tab:orange", "tab:green", "tab:red")):
        ax[0].hist(light[f], bins, histtype="step", density=True, lw=1.4, color=c,
                   label=f"Z$\\to${f[1:]} application, {len(light[f]):,}")
    ax[0].axvline(0.9999, color="gray", ls=":", lw=1)
    ax[0].set_yscale("log")
    ax[0].set_xlabel("BDT score")
    ax[0].set_ylabel("normalised")
    ax[0].set_title("Training class versus all-flavour application", fontsize=10)
    ax[0].legend(fontsize=7, loc="upper center")

    xs = np.arange(len(CUTS))
    for arr, lab, style in ((app_sig, "signal (cache)", "k-"), (app_zbb, "Zbb (cache)", "k--"),
                            (light["zcc"], "Zcc (cache)", "C1-"), (light["zss"], "Zss (cache)", "C2-"),
                            (light["zud"], "Zud (cache)", "C3-")):
        frac = np.array([(arr > c).mean() for c in CUTS])
        ax[1].plot(xs, frac, style, marker="o", ms=3, lw=1.3, label=lab)
    ax[1].set_xticks(xs)
    ax[1].set_xticklabels([f"{c:g}" for c in CUTS], rotation=35, ha="right")
    ax[1].set_yscale("log")
    ax[1].set_xlabel("BDT cut")
    ax[1].set_ylabel("fraction above cut")
    ax[1].set_title("Stored-candidate survival (same collection cut)", fontsize=10)
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.25, which="both")
    fig.tight_layout()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=140)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
