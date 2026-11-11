#!/usr/bin/env python3
"""Signal-photon energy spectrum and energy resolution vs the IDEA ECAL card term.

Truth-matched HELAMP Lb -> Lambda gamma candidates from the v5 Stage-2 files after the
baseline selection (score > --score-cut, |Delta m(p pi)| <= 3 MeV, narrow Armenteros veto,
E(Lb) >= 10.5 GeV, 4.7-6.5 GeV). For the candidate photon: reconstructed and true energy
(reco_energy, reco_mc_energy of its reconstructed particle). sigma(E)/E is the Gaussian core
of (E_reco - E_true)/E_true per true-energy bin (iterative 2-sigma fit window); the card term
is sqrt((0.005 E)^2 + (0.03 sqrt E)^2 + 0.002^2) / E (cards/card_IDEA.tcl, |eta| <= 3).
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import glob
import json
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot
from scipy.optimize import curve_fit

D = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007/signal_physics/*.root"
BR = ["v5_bdt_score", "lb_truth_matched", "lb_lambda_mass", "lb_energy", "lb_mass", "arm_alpha", "arm_qt",
      "lb_photon_index", "reco_energy", "reco_mc_energy"]
BOX = (0.70, 0.75, 0.09, 0.11)


def read(path, cut):
    a = uproot.open(path)["events"].arrays(BR)
    aa = abs(a.arm_alpha)
    m = ((a.v5_bdt_score > cut) & (a.lb_truth_matched == 1) & (abs(a.lb_lambda_mass - 1.115683) <= 0.003)
         & (a.lb_energy >= 10.5) & (a.lb_mass >= 4.7) & (a.lb_mass <= 6.5)
         & ~((aa >= BOX[0]) & (aa <= BOX[1]) & (a.arm_qt >= BOX[2]) & (a.arm_qt <= BOX[3])))
    er = a.reco_energy[a.lb_photon_index][m]; et = a.reco_mc_energy[a.lb_photon_index][m]
    return ak.to_numpy(ak.flatten(er)), ak.to_numpy(ak.flatten(et))


def core(x):
    lo, hi = np.quantile(x, [0.16, 0.84]); mu, s = np.median(x), (hi - lo) / 2
    for _ in range(3):
        sel = x[np.abs(x - mu) < 2 * s]
        h, e = np.histogram(sel, 40); c = 0.5 * (e[1:] + e[:-1])
        try:
            (A, mu, s), cov = curve_fit(lambda v, A, m_, s_: A * np.exp(-0.5 * ((v - m_) / s_) ** 2), c, h, p0=[h.max(), mu, s])
            s = abs(s)
        except RuntimeError:
            break
    return mu, s, np.sqrt(np.diag(cov))[2] if "cov" in dir() else np.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--score-cut", type=float, default=0.99684)
    ap.add_argument("--max-files", type=int, default=20)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    files = sorted(glob.glob(D))[: args.max_files]
    with ProcessPoolExecutor(min(32, len(files))) as ex:
        parts = list(ex.map(read, files, [args.score_cut] * len(files)))
    er = np.concatenate([p[0] for p in parts]); et = np.concatenate([p[1] for p in parts])
    ok = (et > 0) & (er > 0); er, et = er[ok], et[ok]
    edges = np.array([2, 4, 6, 8, 10, 13, 16, 20, 25, 30, 40])
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (et >= lo) & (et < hi)
        if m.sum() < 200:
            continue
        mu, s, se = core(100 * (er[m] - et[m]) / et[m])
        rows.append({"e_lo": float(lo), "e_hi": float(hi), "n": int(m.sum()), "bias_pct": float(mu), "sigma_pct": float(s), "sigma_err": float(se)})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 4.6))
    b = np.linspace(0, 45, 46)
    a1.hist(et, b, histtype="step", lw=1.6, color="black", label="true $E_\\gamma$")
    a1.hist(er, b, histtype="step", lw=1.6, color="#c0392b", label="reconstructed $E_\\gamma$")
    a1.axvline(2, color="0.5", ls=":", lw=1); a1.text(2.4, a1.get_ylim()[1] * 0.9, "2 GeV container threshold", fontsize=8, color="0.4")
    a1.set(xlabel=r"$E_\gamma$ [GeV]", ylabel="selected signal candidates / GeV",
           title=f"signal photon, baseline selection ({len(et):,} candidates, {len(files)} files)")
    a1.legend(frameon=False)
    c = np.array([0.5 * (r["e_lo"] + r["e_hi"]) for r in rows]); w = np.array([0.5 * (r["e_hi"] - r["e_lo"]) for r in rows])
    a2.errorbar(c, [r["sigma_pct"] for r in rows], xerr=w, yerr=[r["sigma_err"] for r in rows], fmt="o", color="#c0392b",
                label="Gaussian core of $(E_{reco}-E_{true})/E_{true}$")
    x = np.linspace(1.5, 40, 300)
    a2.plot(x, 100 * np.sqrt((0.005 * x) ** 2 + (0.03 * np.sqrt(x)) ** 2 + 0.002 ** 2) / x, "k--",
            label=r"IDEA card: $\sqrt{(0.005E)^2+(0.03\sqrt{E})^2+0.002^2}/E$")
    a2.set(xlabel=r"true $E_\gamma$ [GeV]", ylabel=r"$\sigma(E)/E$ [%]", ylim=(0, None), title="signal photon energy resolution")
    a2.legend(frameon=False, fontsize=9)
    fig.tight_layout(); fig.savefig(args.output_dir / "signal_photon_energy_resolution.png", dpi=160); plt.close(fig)
    out = {"files": len(files), "candidates": int(len(et)), "score_cut": args.score_cut, "bins": rows,
           "median_true_energy_gev": float(np.median(et))}
    (args.output_dir / "signal_photon_energy_resolution.json").write_text(json.dumps(out, indent=1) + "\n")
    for r in rows:
        print(f"{r['e_lo']:4.0f}-{r['e_hi']:3.0f} GeV n={r['n']:6d} bias {r['bias_pct']:+.2f}% sigma {r['sigma_pct']:.2f}% (card at centre {100*np.sqrt((0.005*0.5*(r['e_lo']+r['e_hi']))**2+0.03**2*0.5*(r['e_lo']+r['e_hi'])+0.002**2)/(0.5*(r['e_lo']+r['e_hi'])):.2f}%)")


if __name__ == "__main__":
    main()
