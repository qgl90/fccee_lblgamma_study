#!/usr/bin/env python3
"""How each selection stage shapes the PHSP cos(theta_p) acceptance.

Truth-matched PHSP Lb -> Lambda gamma candidates, binned in the true helicity
angle, after each cumulative stage of the chosen selection:
  Stage 1 (offline region: E(Lb) >= 10.5 GeV, |m(p pi) - m_L| <= 12.5 MeV, 4.7-6.5 GeV)
  + Stage 2 BDT score > 0.4
  + BDT score > --score-cut
  + fitted |m(p pi) - m_L| <= 3 MeV
  + narrow Armenteros K0S veto
Efficiency per bin = selected / generated, with the generated decays assumed
flat in cos(theta_p) (PHSP), N_gen = sum(eventsProcessed) (one forced decay per
event); --check-generated verifies the flatness on one Stage-0 chunk with the
repository's generator-level helicity-angle code. The ratio of each stage to
the previous one shows which cut sculpts the acceptance. The Armenteros alpha
against the true angle is drawn to show why the K0S veto removes a cos(theta_p)
band.
"""
import argparse
import glob
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

plt.rcParams.update({"font.size": 11, "legend.fontsize": 9})
STAGE1 = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage1_v5_forced_modes_1m_20261006/Lb2LambdaGamma_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root"
STAGE0 = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks/Lb2LambdaGamma_nev1000000_chunk0_IDEA_edm4hep.root"
BINS = np.linspace(-1, 1, 21)


def read_stage1(path):
    with uproot.open(path) as f:
        n = int(f["eventsProcessed"].member("fVal"))
        a = f["events"].arrays(["lb_truth_matched", "lb_truth_cos_theta_p", "lb_energy", "lb_lambda_mass", "lb_mass"])
    m = ((a.lb_truth_matched == 1) & (a.lb_energy >= 10.5) & (abs(a.lb_lambda_mass - tables.LAMBDA_MASS) <= 0.0125)
         & (a.lb_mass >= 4.7) & (a.lb_mass <= 6.5))
    return n, ak.to_numpy(ak.flatten(a.lb_truth_cos_theta_p[m]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--score-cut", type=float, default=0.99684)
    ap.add_argument("--check-generated", action="store_true")
    ap.add_argument("--cache-dir", type=Path, default=Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables"))
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(32) as ex:
        parts = list(ex.map(read_stage1, sorted(glob.glob(STAGE1))))
    n_gen = sum(p[0] for p in parts)
    stage1 = np.concatenate([p[1] for p in parts])
    ph, _ = tables.load_sample("phsp", workers=32, cache_dir=args.cache_dir)
    truth = (ph.lb_truth_matched == 1).to_numpy()
    base = truth & tables.offline_region(ph).to_numpy()
    steps = [("Stage 1 (offline region)", None),
             ("+ score > 0.4", base),
             (f"+ score > {args.score_cut}", base & (ph.v5_bdt_score > args.score_cut).to_numpy()),
             ("+ |Δm(pπ)| ≤ 3 MeV", truth & scan.selected(ph, "lambda3") & (ph.v5_bdt_score > args.score_cut).to_numpy()),
             ("+ narrow Armenteros veto", truth & scan.selected(ph, "lambda3_arm_narrow") & (ph.v5_bdt_score > args.score_cut).to_numpy())]
    flat = n_gen / (len(BINS) - 1)
    hists, out = [], {"n_generated": n_gen, "bins": BINS.tolist(), "steps": []}
    for label, m in steps:
        x = stage1 if m is None else ph.lb_truth_cos_theta_p.to_numpy()[m]
        h, _ = np.histogram(x, BINS)
        hists.append(h)
        eff = h / flat
        out["steps"].append({"step": label, "selected": int(h.sum()), "total_efficiency": float(h.sum() / n_gen),
                             "efficiency_per_bin": eff.tolist(),
                             "max_over_min": float(eff.max() / eff.min())})
    if args.check_generated:
        from study_cos_theta_p import generated_angles
        rows = generated_angles(Path(STAGE0), 10000)
        g = np.array([r[3] for r in rows])
        hg, _ = np.histogram(g, BINS)
        out["generated_check"] = {"chunk": STAGE0, "decays": len(g), "per_bin": hg.tolist(),
                                  "chi2_flat_ndf": float(((hg - hg.mean())**2 / hg.mean()).sum() / (len(hg) - 1)),
                                  "mean": float(g.mean()), "mean_error": float(g.std() / np.sqrt(len(g)))}
    (args.output_dir / "acceptance_by_stage.json").write_text(json.dumps(out, indent=1) + "\n")

    centers = 0.5 * (BINS[1:] + BINS[:-1])
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.5, 8), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
    colors = ["#999999", "#4a6fa5", "#53a77a", "#e3a33b", "#c0392b"]
    for (label, _), h, c in zip(steps, hists, colors):
        a1.errorbar(centers, h / flat, yerr=np.sqrt(h) / flat, fmt="o-", ms=3, color=c,
                    label=f"{label}: {100 * h.sum() / n_gen:.1f}%")
    a1.set(ylabel="Efficiency per generated decay", ylim=(0, None),
           title="PHSP Λb→Λγ: acceptance in true cos θp by stage")
    a1.legend(frameon=False, loc="lower center")
    for i in range(1, len(steps)):
        r = hists[i] / np.maximum(hists[i - 1], 1)
        a2.plot(centers, r, "o-", ms=3, color=colors[i], label=steps[i][0])
    a2.set(xlabel=r"true $\cos\theta_p$", ylabel="Ratio to previous stage", ylim=(0.6, 1.05))
    a2.grid(alpha=.3); a2.legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout(); fig.savefig(args.output_dir / "acceptance_by_stage.png", dpi=160); plt.close(fig)

    m = steps[3][1]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.hist2d(ph.lb_truth_cos_theta_p.to_numpy()[m], np.abs(ph.arm_alpha.to_numpy()[m]), bins=[40, 60],
              range=[[-1, 1], [0.4, 1.0]], cmap="viridis")
    box = scan.BOXES["narrow"]
    for y in (box["abs_alpha_min"], box["abs_alpha_max"]):
        ax.axhline(y, color="white", ls="--", lw=1)
    ax.set(xlabel=r"true $\cos\theta_p$", ylabel=r"Armenteros $|\alpha|$",
           title="PHSP signal before the veto (dashed: narrow box |α| range)")
    fig.tight_layout(); fig.savefig(args.output_dir / "armenteros_alpha_vs_costhetap.png", dpi=160); plt.close(fig)
    for s in out["steps"]:
        print(f"{s['step']:30s} total {100 * s['total_efficiency']:.1f}%  max/min per bin {s['max_over_min']:.3f}")
    if "generated_check" in out:
        gc = out["generated_check"]
        print(f"generated check: {gc['decays']} decays, chi2/ndf vs flat {gc['chi2_flat_ndf']:.2f}, mean {gc['mean']:+.4f} +- {gc['mean_error']:.4f}")


if __name__ == "__main__":
    main()
