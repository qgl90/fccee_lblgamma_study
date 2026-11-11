#!/usr/bin/env python3
"""Lambda_b -> Lambda eta(gamma gamma) feed-down lineshape for the alpha_gamma toys.

The forced Lambda eta sample (never seen by the BDT, all events usable) after the
same selection as the toy scenario (score > cut, Lambda window, Armenteros veto,
no photon-pair veto unless the scenario has one), in the toy fit range
4700 < m(p pi gamma) < 6500 MeV. Written as a 2D (m, cos theta_p) histogram so the
m-cos theta_p correlation of the feed-down is kept; the expected yield is the
physical weight N_Z B(Z->bb) 2 f_Lb B(Lb->L eta) B(L->p pi) B(eta->gamma gamma) /
events processed (v5_stage2_tables.py). Also stores the m-cos theta_p correlation and
the projections at a softer score to show the shape does not depend on the BDT cut.

Parametric, factorised model (used by toys_with_feeddown.py; justified by the
negligible m-cos theta_p correlation, checked here): m = double-sided Crystal Ball
with a long low-mass tail + a flat term for the high-mass tail, cos theta_p = 4th-order RooPolynomial,
both fitted unbinned-equivalent on 300/100-bin histograms of the selected candidates.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

M_RANGE, CT_RANGE = (4700., 6500.), (-1., 1.)


def selected(f, scenario, cut):
    mb = 1000. * f.lb_mass.to_numpy()
    return (scan.selected(f, scenario) & (f.v5_bdt_score > cut).to_numpy()
            & (mb > M_RANGE[0]) & (mb < M_RANGE[1]))


def fit_parametric(ROOT, mb, ct, out, sample):
    """DSCB + flat in m and RooPolynomial(4) in cos theta_p; returns parameters and chi2/ndf."""
    mB = ROOT.RooRealVar("mB", "m(p#pi#gamma)", *M_RANGE, "MeV/c^{2}")
    ctP = ROOT.RooRealVar("ctP", "cos#theta_{p}", *CT_RANGE)
    # DSCB core at the kinematic edge with a long low-mass power-law tail, plus a small flat
    # term for the high-mass tail (a polynomial x erfc edge model fitted worse, chi2/ndf ~ 3).
    p = {"massE": ROOT.RooRealVar("massE", "", 5437., 5000., 5800.),
         "sigmaE": ROOT.RooRealVar("sigmaE", "", 128., 20., 600.),
         "alphaLE": ROOT.RooRealVar("alphaLE", "", 0.063, 0.01, 10.), "nLE": ROOT.RooRealVar("nLE", "", 60., 0.1, 100.),
         "alphaRE": ROOT.RooRealVar("alphaRE", "", 3.3, 0.05, 10.), "nRE": ROOT.RooRealVar("nRE", "", 2.2, 0.1, 100.),
         "fFlatE": ROOT.RooRealVar("fFlatE", "", 0.0038, 0., 0.2)}
    cb = ROOT.RooCrystalBall("MEtaCB", "", mB, p["massE"], p["sigmaE"], p["alphaLE"], p["nLE"], p["alphaRE"], p["nRE"])
    flat = ROOT.RooPolynomial("MEtaFlat", "", mB, ROOT.RooArgList())
    mpdf = ROOT.RooAddPdf("MEtaPdf", "", ROOT.RooArgList(flat, cb), ROOT.RooArgList(p["fFlatE"]))
    a = {f"eP{i}": ROOT.RooRealVar(f"eP{i}", "", 0., -100., 100.) for i in range(1, 5)}
    cpdf = ROOT.RooPolynomial("angularEtaPdf", "", ctP, ROOT.RooArgList(*a.values()))
    res = {}
    for var, vals, pdf, pars, nb, tag in ((mB, mb, mpdf, p, 300, "mass"), (ctP, ct, cpdf, a, 100, "ctp")):
        h = ROOT.TH1D(f"h_{tag}", "", nb, var.getMin(), var.getMax())
        h.FillN(len(vals), np.ascontiguousarray(vals, dtype=np.float64), np.ones(len(vals)))
        d = ROOT.RooDataHist(f"d_{tag}", "", ROOT.RooArgList(var), h)
        r = pdf.fitTo(d, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.Strategy(2))
        fr = var.frame(ROOT.RooFit.Bins(nb)); d.plotOn(fr); pdf.plotOn(fr)
        npar = r.floatParsFinal().getSize()
        res[tag] = {"status": r.status(), "chi2_ndf": fr.chiSquare(npar), "bins": nb,
                    **{k: (v.getVal(), v.getError()) for k, v in pars.items()}}
        c = ROOT.TCanvas("c", "", 800, 550); fr.SetTitle(f"{sample} feed-down, {tag}"); fr.Draw()
        c.SaveAs(str(out / f"feeddown_{sample}_{tag}_fit.png")); c.Close()
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--scenario", default="lambda3_arm_narrow")
    ap.add_argument("--score-cut", type=float, default=0.99684)
    ap.add_argument("--soft-score-cut", type=float, default=0.9)
    ap.add_argument("--mass-bins", type=int, default=60)
    ap.add_argument("--ct-bins", type=int, default=20)
    ap.add_argument("--sample", default="lambda_eta")
    ap.add_argument("--cache-dir", type=Path, default=Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables"))
    args = ap.parse_args()
    out = args.output_dir.resolve(); out.mkdir(parents=True, exist_ok=True)
    f, info = tables.load_sample(args.sample, workers=16, cache_dir=args.cache_dir)
    m = selected(f, args.scenario, args.score_cut)
    mb, ct, w = 1000. * f.lb_mass.to_numpy()[m], f.lb_cos_theta_p.to_numpy()[m], f.weight.to_numpy()[m]
    soft = selected(f, args.scenario, args.soft_score_cut)
    mbs, cts = 1000. * f.lb_mass.to_numpy()[soft], f.lb_cos_theta_p.to_numpy()[soft]
    me, ce = np.linspace(*M_RANGE, args.mass_bins + 1), np.linspace(*CT_RANGE, args.ct_bins + 1)
    h2, _, _ = np.histogram2d(mb, ct, (me, ce))

    import ROOT
    ROOT.gROOT.SetBatch(True)
    rf = ROOT.TFile(str(out / f"feeddown_{args.sample}.root"), "RECREATE")
    th2 = ROOT.TH2D(f"h2_{args.sample}", ";m(p#pi#gamma) [MeV];cos#theta_{p}", args.mass_bins, *M_RANGE, args.ct_bins, *CT_RANGE)
    for i in range(args.mass_bins):
        for j in range(args.ct_bins):
            th2.SetBinContent(i + 1, j + 1, h2[i, j]); th2.SetBinError(i + 1, j + 1, np.sqrt(h2[i, j]))
    th2.Write(); rf.Close()

    edges_sig = (5400., 5900.)
    win = (mb > edges_sig[0]) & (mb < edges_sig[1])
    res = {"sample": args.sample, "scenario": args.scenario, "score_cut": args.score_cut,
           "definition": "selected candidates (no truth requirement), 4700-6500 MeV",
           "raw_candidates": int(m.sum()), "expected_yield": float(w.sum()),
           "expected_yield_signal_window_5400_5900": float(w[win].sum()),
           "weight_per_candidate": float(w.mean()), "events_processed": info["events_processed"],
           "mass_quantiles_10_50_90": np.percentile(mb, [10, 50, 90]).tolist(),
           "ctp_mean": float(ct.mean()), "corr_m_ctp": float(np.corrcoef(mb, ct)[0, 1]),
           "ctp_mean_by_mass_slice": {f"{lo:.0f}-{hi:.0f}": float(ct[(mb >= lo) & (mb < hi)].mean())
                                      for lo, hi in zip((4700, 5000, 5300, 5600), (5000, 5300, 5600, 6500))},
           "binning": {"mass": [args.mass_bins, *M_RANGE], "ctp": [args.ct_bins, *CT_RANGE]},
           "soft_score": {"cut": args.soft_score_cut, "raw_candidates": int(soft.sum()),
                          "mass_quantiles_10_50_90": np.percentile(mbs, [10, 50, 90]).tolist(),
                          "ctp_mean": float(cts.mean())},
           "projections": {"mass_edges": me.tolist(), "mass": h2.sum(1).tolist(),
                           "ctp_edges": ce.tolist(), "ctp": h2.sum(0).tolist(),
                           "mass_soft": np.histogram(mbs, me)[0].tolist(), "ctp_soft": np.histogram(cts, ce)[0].tolist()},
           "root_file": str(out / f"feeddown_{args.sample}.root")}
    res["parametric"] = fit_parametric(ROOT, mb, ct, out, args.sample)
    (out / f"feeddown_{args.sample}.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "projections"}, indent=1))


if __name__ == "__main__":
    main()
