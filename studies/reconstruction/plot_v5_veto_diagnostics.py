#!/usr/bin/env python3
"""Armenteros K0S-veto and pi0/eta-veto diagnostics on the v5 Stage-2 tables.

Truth fields (lb_truth_matched, pair_parent_pdg, photon_parent_pdg) are used
only to label candidates after the reconstructed selection. Trained samples
use validation + test events. The background is shown at a looser BDT score
(--shape-score, default 0.9) for MC statistics, as for the toy angular shape,
and counted at the final score.
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

plt.rcParams.update({"font.size": 11, "legend.fontsize": 9})
CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables")


def heldout(f, name):
    return f.v5_bdt_split.isin([1, 2]).to_numpy() if name in tables.TRAINED else np.ones(len(f), bool)


def sel(f, name, scenario, cut, kind):
    m = scan.selected(f, scenario) & (f.v5_bdt_score > cut).to_numpy() & heldout(f, name)
    if kind == "signal":
        m &= (f.lb_truth_matched == 1).to_numpy()
    elif kind == "background":
        m &= (f.lb_truth_matched != 1).to_numpy()
    return m


def draw_box(ax, box, color, label):
    for s in (1, -1):
        a0, a1 = sorted((s * box["abs_alpha_min"], s * box["abs_alpha_max"]))
        ax.add_patch(plt.Rectangle((a0, box["qt_min_gev"]), a1 - a0, box["qt_max_gev"] - box["qt_min_gev"],
                                   fill=False, ec=color, lw=1.4, label=label if s == 1 else None))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--score-cut", type=float, default=0.99684)
    ap.add_argument("--shape-score", type=float, default=0.9)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fr = {s: tables.load_sample(s, workers=32, cache_dir=CACHE)[0]
          for s in ("signal", "zbb", "zcc", "zss", "lambda_eta", "lambda_pi0")}
    bg = ("zbb", "zcc", "zss")
    out = {"score_cut": args.score_cut, "shape_score": args.shape_score}

    # Armenteros plane after BDT + Lambda +-3 MeV, before any veto.
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    s = fr["signal"]; m = sel(s, "signal", "lambda3", args.score_cut, "signal")
    axes[0].hist2d(s.arm_alpha[m], s.arm_qt[m], bins=[120, 80], range=[[-1, 1], [0, 0.25]], cmap="Reds", cmin=1)
    axes[0].set(title=f"HELAMP signal (score > {args.score_cut}, Λ ±3 MeV)", xlabel=r"Armenteros $\alpha$",
                ylabel=r"$q_T$ [GeV]")
    cats = {"K0S pair (310)": ("#4a6fa5", lambda f: f.pair_parent_pdg == 310),
            "Λ pair (3122)": ("#53a77a", lambda f: f.pair_parent_pdg == 3122),
            "other / no common parent": ("#999999", lambda f: ~f.pair_parent_pdg.isin([310, 3122]))}
    for label, (color, fn) in cats.items():
        xs, ys = [], []
        for b in bg:
            f = fr[b]; mm = sel(f, b, "lambda3", args.shape_score, "background") & fn(f).to_numpy()
            xs.append(f.arm_alpha.to_numpy()[mm]); ys.append(f.arm_qt.to_numpy()[mm])
        x, y = np.concatenate(xs), np.concatenate(ys)
        axes[1].scatter(x, y, s=4, color=color, alpha=.6, label=f"{label}: {len(x)}")
    axes[1].set(title=f"Zbb+Zcc+Zss non-matched (score > {args.shape_score}, Λ ±3 MeV)", xlabel=r"Armenteros $\alpha$")
    for ax in axes:
        draw_box(ax, scan.BOXES["narrow"], "black", "narrow veto box")
        draw_box(ax, scan.BOXES["broad"], "#c0392b", "broad veto box")
        ax.set_xlim(-1, 1); ax.set_ylim(0, 0.25)
    axes[1].legend(frameon=False, loc="upper center", fontsize=8)
    fig.tight_layout(); fig.savefig(args.output_dir / "armenteros_plane.png", dpi=160); plt.close(fig)

    # Armenteros table: signal kept and K0S-parent background removed per box.
    rows = {}
    for scen in ("lambda3", "lambda3_arm_narrow", "lambda3_arm_broad"):
        sig = int(sel(fr["signal"], "signal", scen, args.score_cut, "signal").sum())
        r = {"signal_raw": sig}
        for cut, tag in ((args.score_cut, "final"), (args.shape_score, "shape")):
            k0s = other = 0
            for b in bg:
                f = fr[b]; mm = sel(f, b, scen, cut, "background")
                k0s += int((mm & (f.pair_parent_pdg == 310).to_numpy()).sum()); other += int((mm & (f.pair_parent_pdg != 310).to_numpy()).sum())
            r[f"bkg_{tag}"] = {"k0s_pair": k0s, "other": other}
        rows[scen] = r
    out["armenteros"] = rows

    # pi0 / eta pair distances after Lambda +-3 MeV + narrow Armenteros.
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    samples = [("HELAMP signal", "signal", "signal", args.score_cut, "#c0392b"),
               ("Λb→Λπ⁰(γγ)", "lambda_pi0", "all", args.score_cut, "#8c564b"),
               ("Λb→Λη(γγ)", "lambda_eta", "all", args.score_cut, "#e3a33b")]
    for var, ax, edge, win in (("d_pi0_all", axes[0], 0.3, scan.VETO_WINDOWS["pi0"]),
                               ("d_eta_all", axes[1], 0.4, scan.VETO_WINDOWS["eta"])):
        bins = np.linspace(0, edge, 61)
        for label, name, kind, cut, color in samples:
            f = fr[name]; mm = sel(f, name, "lambda3_arm_narrow", cut, kind)
            v = f[var].to_numpy()[mm]
            ax.hist(v[np.isfinite(v)], bins, density=True, histtype="step", lw=1.5, color=color,
                    label=f"{label} ({100 * np.mean(v > win):.1f}% pass)")
        v = np.concatenate([fr[b][var].to_numpy()[sel(fr[b], b, "lambda3_arm_narrow", args.shape_score, "background")] for b in bg])
        ax.hist(v[np.isfinite(v)], bins, density=True, histtype="step", lw=1.5, color="#4a6fa5",
                label=f"Z→qq̄ non-matched, score > {args.shape_score} ({100 * np.mean(v > win):.1f}% pass)")
        ax.axvline(win, color="k", ls="--", lw=1)
        ax.set(xlabel=("min |m(γγ)−m(π⁰)|" if "pi0" in var else "min |m(γγ)−m(η)|") + " [GeV], same hemisphere",
               ylabel="normalised")
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Photon-pair veto variables after Λ ±3 MeV + narrow Armenteros (candidates without partner: off-scale, pass)", fontsize=10)
    fig.tight_layout(); fig.savefig(args.output_dir / "pi0_eta_veto_variables.png", dpi=160); plt.close(fig)

    # Truth origin of the chosen photon in the background.
    origin = {}
    for cut, tag in ((args.score_cut, "final"), (args.shape_score, "shape")):
        for scen in ("lambda3_arm_narrow", "lambda3_arm_narrow_pi0", "lambda3_arm_narrow_pi0eta"):
            cnt = {"pi0": 0, "eta": 0, "other": 0, "unmatched": 0}
            for b in bg:
                f = fr[b]; mm = sel(f, b, scen, cut, "background")
                pdg = f.photon_parent_pdg.to_numpy()[mm]
                cnt["pi0"] += int((pdg == 111).sum()); cnt["eta"] += int((pdg == 221).sum())
                cnt["unmatched"] += int((pdg <= 0).sum()); cnt["other"] += int(((pdg > 0) & ~np.isin(pdg, [111, 221])).sum())
            origin[f"{scen}@{tag}"] = cnt
    out["background_photon_origin"] = origin
    (args.output_dir / "veto_diagnostics.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
