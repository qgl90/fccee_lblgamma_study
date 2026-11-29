#!/usr/bin/env python3
"""Regenerate the bmumugamma web-page figures from frozen study outputs.

Usage: make_page_figures.py [peaks] [eff] [expect]   (default: all)

Reads frozen Stage 1 chunks under outputs/studies/ and gen/reco caches in
/tmp (rebuilt lazily where cheap, otherwise requires the cache from the
documented analysis runs - see tools/bmumugamma_page/README.md).
Writes PNGs to the EOS web directory.
"""
import sys
from pathlib import Path

import awkward as ak
import glob
import numpy as np
import uproot

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
OUT = Path("/eos/user/r/rquaglia/www/workshare/bmumugamma_fccee/plots")
plt.rcParams.update({"font.size": 11, "figure.dpi": 110})


def load_stage1(study, sample, mass_branch, truth_branch):
    ms, tms = [], []
    for f in sorted(glob.glob(
            str(REPO / f"outputs/studies/{study}/stage1/{sample}/chunk_*.root"))):
        t = uproot.open(f)["events"]
        ms.append(ak.to_numpy(ak.flatten(t[mass_branch].array())))
        tms.append(ak.to_numpy(ak.flatten(t[truth_branch].array())) == 1)
    return np.concatenate(ms), np.concatenate(tms)


def peaks():
    specs = [
        ("peak_bs_100k", "Bs", "bs2mumugamma_v5_q2scan_100k",
         "bs2mumugamma_phsp", "bs_mass", "bs_truth_matched", 5.36689,
         (4.6, 6.3, 85), "tab:red"),
        ("peak_bd_100k", "Bd", "bd2mumugamma_v5_q2scan_100k",
         "bd2mumugamma_phsp", "bs_mass", "bs_truth_matched", 5.27965,
         (4.6, 6.3, 85), "tab:blue"),
        ("peak_gg_100k", "gg", "bs2gammagamma_v5_peaks_100k",
         "bs2gammagamma_phsp", "gg_mass", "gg_truth_matched", 5.36689,
         (4.0, 6.5, 100), "tab:green"),
    ]
    for name, tag, study, sample, mbr, tbr, mtrue, (lo, hi, nb), col in specs:
        m, tm = load_stage1(study, sample, mbr, tbr)
        print(f"{tag}: candidates={len(m)} matched={tm.sum()} "
              f"purity={tm.mean()*100:.1f}%")
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        ax.hist(m, bins=np.linspace(lo, hi, nb), histtype="stepfilled",
                color="0.85", label="all candidates")
        ax.hist(m[tm], bins=np.linspace(lo, hi, nb), histtype="step",
                color=col, lw=1.4, label="truth-matched")
        ax.axvline(mtrue, color="k", ls="--", lw=1)
        ax.set_xlabel(r"$m$ [GeV]"); ax.set_ylabel("candidates / bin")
        ax.grid(alpha=0.3); ax.legend(frameon=False)
        ax.set_title(f"{tag} 100k peak", fontsize=10)
        fig.tight_layout()
        fig.savefig(OUT / f"{name}.png"); plt.close(fig)
    print("peaks done")


def _eff_curve(npz, tag):
    d = np.load(npz)
    gmm, geg = d["gmm"], d["geg"]
    mu2, pho, mch = d["mu2"], d["pho"], d["mch"]
    reco3 = mu2 & pho
    bins = np.array([0., 0.5, 1., 1.5, 2., 2.5, 3., 3.5, 4., 4.5, 5., 5.28])
    ib = np.digitize(gmm, bins) - 1
    c, er, em = [], [], []
    for b in range(len(bins) - 1):
        s = ib == b
        n = s.sum()
        if not n:
            continue
        c.append(0.5 * (bins[b] + bins[b + 1]))
        r = reco3[s].mean(); m = mch[s].mean()
        er.append((r, np.sqrt(r * (1 - r) / n)))
        em.append((m, np.sqrt(m * (1 - m) / n)))
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.errorbar(c, [x[0] for x in er], yerr=[x[1] for x in er], fmt="o-",
                ms=4, label="daughters reconstructed")
    ax.errorbar(c, [x[0] for x in em], yerr=[x[1] for x in em], fmt="s-",
                ms=4, label="selected + truth-matched")
    ax.set_xlabel(r"generated $m_{\mu\mu}$ [GeV]"); ax.set_ylabel("efficiency")
    ax.set_ylim(0, 0.8); ax.grid(alpha=0.3); ax.legend(frameon=False)
    ax.set_title(f"{tag} per-q2 efficiency (100k)", fontsize=10)
    fig.tight_layout()
    suffix = "_bd" if "bd" in tag else ""
    fig.savefig(OUT / f"eff_vs_q2{suffix}.png")
    plt.close(fig)

    ths = [2.0, 1.5, 1.0, 0.75, 0.5]
    regions = [("m_{\\mu\\mu}<1.70", 0.21, 1.70), ("[1.70,2.88]", 1.70, 2.88),
               ("[3.92,m_B]", 3.92, 5.4), ("m_{\\mu\\mu}>4.9", 4.9, 5.4)]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for name, lo, hi in regions:
        s = (gmm >= lo) & (gmm < hi)
        y = [(mu2[s] & (pho[s] | ((geg[s] > t_) & (geg[s] < 2)))).mean() *
             (0.95 if t_ < 2 else 1.) for t_ in ths]
        ax.plot(ths, y, "o-", ms=4, label=name)
    ax.invert_xaxis()
    ax.set_xlabel(r"photon threshold [GeV]"); ax.set_ylabel("signal fraction of generated")
    ax.grid(alpha=0.3); ax.legend(frameon=False, fontsize=9)
    ax.set_title(f"{tag} threshold scan", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / f"threshold_scan{suffix}.png")
    plt.close(fig)
    print(f"eff {tag} done")


def eff():
    _eff_curve("/tmp/bs_100k.npz", "Bs")
    _eff_curve("/tmp/bd_100k.npz", "Bd")


def expect():
    bs = np.load("/tmp/exp_bs.npy"); bd = np.load("/tmp/exp_bd.npy")
    N_BS, N_BD, BR_BS, BR_BD = 1.8e11, 7.2e11, 3.0e-10, 5.0e-12
    wbs, wbd = N_BS * BR_BS / 100000., N_BD * BR_BD / 100000.
    fig, ax = plt.subplots(figsize=(6.8, 4.3))
    bins = np.linspace(4.6, 6.3, 85)
    ax.hist(bs[:, 1], bins=bins, weights=np.full(len(bs), wbs),
            histtype="step", color="tab:red", lw=1.6, label=r"$B_s^0$ SM")
    ax.hist(bd[:, 1], bins=bins, weights=np.full(len(bd), wbd),
            histtype="step", color="tab:blue", lw=1.6, label=r"$B^0$ SM")
    ax.set_yscale("log"); ax.set_ylim(5e-3, 60)
    ax.set_xlabel(r"$m_{\mu\mu\gamma}$ [GeV]")
    ax.set_ylabel("expected events / 20 MeV")
    ax.grid(alpha=0.3); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(OUT / "expectation_1d.png"); plt.close(fig)

    regions = [("I: m$_{\\mu\\mu}$<1.70 GeV", 0.21, 1.70),
               ("II: [1.70, 2.88] GeV", 1.70, 2.88),
               ("III: [3.92, m$_{B}$] GeV", 3.92, 5.5)]
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    for ax, (name, lo, hi) in zip(axes, regions):
        sb = bs[(bs[:, 0] >= lo) & (bs[:, 0] < hi), 1]
        sd = bd[(bd[:, 0] >= lo) & (bd[:, 0] < hi), 1]
        bins = np.linspace(4.6, 6.3, 51)
        ax.hist(sb, bins=bins, weights=np.full(len(sb), wbs),
                histtype="step", color="tab:red", lw=1.4,
                label=fr"$B_s$ SM: {len(sb)*wbs:.1f} ev")
        ax.hist(sd, bins=bins, weights=np.full(len(sd), wbd),
                histtype="step", color="tab:blue", lw=1.4,
                label=fr"$B^0$ SM: {len(sd)*wbd:.2f} ev")
        ax.set_yscale("log"); ax.set_ylim(2e-3, 40)
        ax.set_xlabel(r"$m_{\mu\mu\gamma}$ [GeV]")
        ax.grid(alpha=0.3); ax.legend(frameon=False, fontsize=9)
        ax.set_title(name, fontsize=10)
    axes[0].set_ylabel("expected events / 33 MeV")
    fig.tight_layout(); fig.savefig(OUT / "expectation_q2regions.png")
    plt.close(fig)
    print("expect done")


if __name__ == "__main__":
    todo = sys.argv[1:] or ["peaks", "eff", "expect"]
    for section in todo:
        globals()[section]()
