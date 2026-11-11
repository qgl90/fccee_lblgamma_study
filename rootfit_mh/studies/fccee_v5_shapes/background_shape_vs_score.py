#!/usr/bin/env python3
"""Background-shape checks for the toy model: dependence on the BDT score and on the mass region.

Weighted non-matched Zbb+Zcc+Zss, validation + test partitions, for one selection scenario:
  * exponential mass slope (unbinned weighted ML, 4700-6500 MeV) vs BDT score cut
  * cos(theta_p) shape vs BDT score cut (full fit range)
  * cos(theta_p) shape in the low sideband / signal window / high sideband at a looser score
  * truth composition (photon parent, p-pi common parent, Lambda parent) at the final cut,
    as evaluation labels only
Writes background_shape_vs_score.json and two plots.
"""
import argparse
import json
from collections import Counter
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables")
LO, HI = 4700., 6500.
BINS = np.linspace(-1, 1, 11)


def slope_fit(x, w):
    w = w * len(w) / w.sum()

    def nll(k):
        return -np.sum(w * (k * x - np.log((np.exp(k * HI) - np.exp(k * LO)) / k)))
    k = minimize_scalar(nll, bounds=(-0.01, -1e-7), method="bounded").x
    h = 1e-6
    return k, 1. / np.sqrt((nll(k + h) - 2 * nll(k) + nll(k - h)) / h**2)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--scenario", default="lambda3_arm_narrow")
    ap.add_argument("--final-score", type=float, default=0.99684)
    ap.add_argument("--shape-score", type=float, default=0.9)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fr = {s: tables.load_sample(s, workers=32, cache_dir=CACHE)[0] for s in ("zbb", "zcc", "zss")}

    def pick(cut, lo=4.7, hi=6.5):
        parts = []
        for s, f in fr.items():
            m = (scan.selected(f, args.scenario) & (f.v5_bdt_score > cut).to_numpy() & (f.lb_truth_matched != 1).to_numpy()
                 & f.v5_bdt_split.isin([1, 2]).to_numpy() & f.lb_mass.between(lo, hi).to_numpy())
            parts.append(f[m].assign(sample=s))
        import pandas as pd
        return pd.concat(parts, ignore_index=True)

    out = {"scenario": args.scenario, "final_score": args.final_score, "shape_score": args.shape_score,
           "mass_slope_vs_score": [], "angle_vs_score": {}, "angle_by_mass_region": {}}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.6))
    centers = 0.5 * (BINS[1:] + BINS[:-1])
    for cut, color in ((0.5, "#999999"), (0.9, "#4a6fa5"), (0.99, "#53a77a"), (args.final_score, "#c0392b")):
        d = pick(cut)
        k, e = slope_fit(1000. * d.lb_mass.to_numpy(), d.weight.to_numpy())
        out["mass_slope_vs_score"].append({"score_cut": cut, "raw_mc": len(d), "slope_per_gev": 1000 * k, "error": 1000 * e})
        h, _ = np.histogram(d.lb_cos_theta_p, BINS, weights=d.weight); h2, _ = np.histogram(d.lb_cos_theta_p, BINS, weights=d.weight**2)
        n = h.sum() / len(h)
        out["angle_vs_score"][str(cut)] = {"raw_mc": len(d), "shape": (h / n).tolist(), "error": (np.sqrt(h2) / n).tolist()}
        if cut >= 0.9:
            a1.errorbar(centers, h / n, yerr=np.sqrt(h2) / n, fmt="o-", ms=4, color=color, label=f"score > {cut}: {len(d)} MC")
        xm = np.linspace(4.7, 6.5, 37)
        hm, _ = np.histogram(d.lb_mass, xm, weights=d.weight)
        a2.stairs(hm / hm.sum(), xm, color=color, lw=1.5, label=f"score > {cut}: slope {1000 * k:+.2f} ± {1000 * e:.2f} /GeV")
    a1.axhline(1, color="0.6", ls=":"); a1.set(xlabel=r"$\cos\theta_p$ (4.7–6.5 GeV)", ylabel="weighted, mean 1",
                                               title="background cos θp vs BDT score"); a1.legend(frameon=False, fontsize=8)
    a2.set(xlabel=r"$m(p\pi\gamma)$ [GeV]", ylabel="normalised", title="background mass vs BDT score (BDT sculpts the mass)")
    a2.legend(frameon=False, fontsize=8)
    fig.suptitle(f"Zbb+Zcc+Zss non-matched, {args.scenario}, validation+test", fontsize=10)
    fig.tight_layout(); fig.savefig(args.output_dir / "background_shape_vs_score.png", dpi=150); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for (lo, hi), lab, col in (((4.7, 5.4), "low sideband 4.7–5.4", "#4a6fa5"), ((5.4, 5.9), "signal window 5.4–5.9", "#c0392b"),
                               ((5.9, 6.5), "high sideband 5.9–6.5", "#53a77a"), ((4.7, 6.5), "full fit range", "black")):
        d = pick(args.shape_score, lo, hi)
        h, _ = np.histogram(d.lb_cos_theta_p, BINS, weights=d.weight); h2, _ = np.histogram(d.lb_cos_theta_p, BINS, weights=d.weight**2)
        n = h.sum() / len(h)
        out["angle_by_mass_region"][lab] = {"raw_mc": len(d), "shape": (h / n).tolist(), "error": (np.sqrt(h2) / n).tolist()}
        ax.errorbar(centers, h / n, yerr=np.sqrt(h2) / n, fmt="o-" if lo != 4.7 or hi != 6.5 else "s--", ms=4, color=col,
                    label=f"{lab}: {len(d)} MC")
    ax.axhline(1, color="0.6", ls=":")
    ax.set(xlabel=r"$\cos\theta_p$", ylabel="weighted, mean 1", title=f"background cos θp by mass region (score > {args.shape_score})")
    ax.legend(frameon=False, fontsize=8); fig.tight_layout()
    fig.savefig(args.output_dir / "background_costhetap_by_mass_region.png", dpi=150); plt.close(fig)

    d = pick(args.final_score)
    out["final_cut_composition"] = {
        "raw_mc": len(d),
        "photon_parent_abs_pdg": Counter(map(int, d.photon_parent_pdg)).most_common(8),
        "pair_parent_abs_pdg": Counter(map(int, d.pair_parent_pdg)).most_common(5),
        "photon_from_lb_mass_quantiles_gev": np.quantile(d.lb_mass[d.photon_parent_pdg == 5122], [.1, .5, .9]).tolist(),
        "photon_from_lb_fraction_in_window": float(d.lb_mass[d.photon_parent_pdg == 5122].between(5.4, 5.9).mean()),
    }
    (args.output_dir / "background_shape_vs_score.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out["mass_slope_vs_score"], indent=1)); print(json.dumps(out["final_cut_composition"]))


if __name__ == "__main__":
    main()
