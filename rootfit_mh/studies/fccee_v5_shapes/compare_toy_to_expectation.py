#!/usr/bin/env python3
"""Overlay one generated Lb2LGamma toy on the FCC-ee MC expectation it was built from.

The toy sample is the macro's single-toy dataset (plots/Toys_Results.txt: mB [MeV],
ctP per line) with nData = S + B expected candidates in 4700-6500 MeV. The MC
expectation is the weighted v5 Stage-2 selection (validation + test partitions of
the trained samples, scaled by their event fraction): truth-matched HELAMP signal
stacked on non-matched Zbb, Zcc, Zss. Lambda eta / Lambda pi0 feed-down is drawn
as an outline: it is not part of the two-component toy model.
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

plt.rcParams.update({"font.size": 11, "legend.fontsize": 8})
CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables")
COL = {"zbb": "#4a6fa5", "zcc": "#9b7fc4", "zss": "#53a77a", "signal": "#e8a0a0"}
LAB = {"zbb": "MC Z→bb̄", "zcc": "MC Z→cc̄", "zss": "MC Z→ss̄", "signal": "MC Λb→Λγ"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--toy-dir", type=Path, required=True)
    ap.add_argument("--inputs", type=Path, required=True, help="fit_inputs.json of the scenario")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    meta = json.loads(args.inputs.read_text())
    scen, cut = meta["scenario"], meta["score_cut"]
    toy = np.loadtxt(args.toy_dir / "plots/Toys_Results.txt")
    frames = {s: tables.load_sample(s, workers=32, cache_dir=CACHE) for s in ("zbb", "zcc", "zss", "signal", "lambda_eta", "lambda_pi0")}
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for ax, col, bins, xlabel in ((axes[0], 0, np.linspace(4700, 6500, 37), r"$m(p\pi\gamma)$ [MeV]"),
                                  (axes[1], 1, np.linspace(-1, 1, 21), r"$\cos\theta_p$ (4.7–6.5 GeV)")):
        bottom = np.zeros(len(bins) - 1)
        for name in ("zbb", "zcc", "zss", "signal"):
            f, info = frames[name]
            m = scan.selected(f, scen) & (f.v5_bdt_score > cut).to_numpy() & f.v5_bdt_split.isin([1, 2]).to_numpy()
            m &= (f.lb_truth_matched == 1).to_numpy() if name == "signal" else (f.lb_truth_matched != 1).to_numpy()
            frac = info["split_fraction"]["1"] + info["split_fraction"]["2"]
            x = 1000. * f.lb_mass.to_numpy()[m] if col == 0 else f.lb_cos_theta_p.to_numpy()[m]
            h, _ = np.histogram(x, bins, weights=f.weight.to_numpy()[m] / frac)
            ax.stairs(h + bottom, bins, baseline=bottom, fill=True, color=COL[name], alpha=.9,
                      label=f"{LAB[name]} ({h.sum():.3g}; {m.sum()} MC)")
            bottom += h
        feed = np.zeros(len(bins) - 1)
        for name in ("lambda_eta", "lambda_pi0"):
            f, _ = frames[name]
            m = scan.selected(f, scen) & (f.v5_bdt_score > cut).to_numpy()
            x = 1000. * f.lb_mass.to_numpy()[m] if col == 0 else f.lb_cos_theta_p.to_numpy()[m]
            feed += np.histogram(x, bins, weights=f.weight.to_numpy()[m])[0]
        ax.stairs(bottom + feed, bins, color="#e3a33b", lw=1.2, ls="--", label=f"+ Λη, Λπ⁰ feed-down ({feed.sum():.3g}; not in toy model)")
        h, _ = np.histogram(toy[:, col], bins)
        c = 0.5 * (bins[1:] + bins[:-1])
        ax.errorbar(c, h, yerr=np.sqrt(h), fmt="o", color="black", ms=3.5, label=f"one generated toy ({len(toy):,} events)")
        ax.set(xlabel=xlabel, ylabel="Candidates / bin")
        ax.legend(frameon=False, loc="upper right" if col == 0 else "upper center")
        ax.set_ylim(0, 1.35 * max(h.max(), (bottom + feed).max()))
    fig.suptitle(f"{scen}, BDT score > {cut}: toy generation vs FCC-ee MC expectation (signal model: "
                 f"{meta.get('signal_model_for_toys', 'dscb')})", fontsize=11)
    fig.tight_layout(); fig.savefig(args.output, dpi=150); plt.close(fig)
    print(args.output)


if __name__ == "__main__":
    main()
