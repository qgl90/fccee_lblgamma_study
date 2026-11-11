#!/usr/bin/env python3
"""Derive the Lb2LGamma toy-fit inputs from the v5 Stage-2 samples, per selection scenario.

For each scenario of scan_v5_stage2_fom.py at a fixed BDT score cut:
  acceptance   c1P..c4P: dGoverdctPSigPdf (rootfit_mh, unchanged) with alphaG = 0
               fitted to the reconstructed cos(theta_p) of selected, truth-matched
               PHSP candidates (flat in cos(theta_p) at generation; never seen by
               the BDT, so all events are used)
  closure      alphaG fitted to selected truth-matched HELAMP candidates with that
               acceptance fixed. The HELAMP generator has |alpha_gamma| = 1 and
               alpha_Lambda = 0.642 while the PDF fixes alpha_Lambda = 0.754, so the
               expected result is |alphaG| = 0.642/0.754 = 0.851
  signal mass  double-sided Crystal Ball (RooCrystalBall, as in the macro) to the
               HELAMP candidates, m in MeV over 4700-6500
  background   exponential in m and 4th-order RooPolynomial in cos(theta_p), fitted
               (weighted) to the non-matched Zbb+Zcc+Zss candidates
  yields       S and B in the full fit range: nData = S + B, fSig = S / nData.
               B per species is max(N, floor) x weight (3-event 95% CL floor)
Trained samples (signal, Zbb, Zcc, Zss) use validation + test events only, each
weight divided by (f_validation + f_test). The Lambda eta / Lambda pi0 feed-down
is reported but is not a component of the two-component toy model.

Writes, per scenario: Lb2LG_ForGeneration.input and Lb2LG.input in the macro's
format, fit_inputs.json and diagnostic plots.
"""
import argparse
import json
from pathlib import Path
import shutil
import sys

import numpy as np
import ROOT

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

ROOT.gROOT.SetBatch(True)
ALPHA_LAMBDA_PDF, ALPHA_LAMBDA_GEN = 0.754, (0.906**2 - 0.423**2) / (0.906**2 + 0.423**2)
BG = scan.BG


def compile_pdf(build):
    """Compile the original rootfit_mh PDF class (copied under the names it includes)."""
    build.mkdir(parents=True, exist_ok=True)
    src = REPO / "rootfit_mh"
    shutil.copy(src / "dGoverdctPSigPdf (1).h", build / "dGoverdctPSigPdf.h")
    shutil.copy(src / "dGoverdctPSigPdf (1).cxx", build / "dGoverdctPSigPdf.cxx")
    ROOT.gSystem.Load("libRooFit")
    ROOT.gSystem.ChangeDirectory(str(build))
    if ROOT.gROOT.ProcessLine(f'.L {build / "dGoverdctPSigPdf.cxx"}+') != 0 and not hasattr(ROOT, "dGoverdctPSigPdf"):
        raise RuntimeError("could not compile dGoverdctPSigPdf")


def mask(f, scenario, cut, kind):
    m = scan.selected(f, scenario) & (f.v5_bdt_score > cut).to_numpy()
    if kind == "signal":
        m &= (f.lb_truth_matched == 1).to_numpy()
    elif kind == "background":
        m &= (f.lb_truth_matched != 1).to_numpy()
    return m


def heldout(f, info, name):
    """Validation + test events and the weight scale for trained samples; all events otherwise."""
    if name not in tables.TRAINED:
        return np.ones(len(f), bool), 1.0
    fr = info[name]["split_fraction"]
    return f.v5_bdt_split.isin([1, 2]).to_numpy(), fr["1"] + fr["2"]


def binned(var, values, nbins, lo, hi, weights=None):
    h = ROOT.TH1D(f"h_{var.GetName()}_{np.random.randint(1e9)}", "", nbins, lo, hi)
    h.Sumw2()
    w = np.ones(len(values)) if weights is None else weights
    h.FillN(len(values), np.ascontiguousarray(values, dtype=np.float64), np.ascontiguousarray(w, dtype=np.float64))
    return ROOT.RooDataHist(f"d_{var.GetName()}", "", ROOT.RooArgList(var), h), h


def plot(var, data, pdf, path, title, nbins=None, components=None):
    c = ROOT.TCanvas("c", "", 800, 550)
    frame = var.frame(ROOT.RooFit.Title(title)) if nbins is None else var.frame(ROOT.RooFit.Bins(nbins), ROOT.RooFit.Title(title))
    data.plotOn(frame)
    pdf.plotOn(frame, ROOT.RooFit.LineColor(ROOT.kBlue))
    frame.Draw()
    c.SaveAs(str(path))
    c.Close()


def fit_scenario(name, frames, info, cut, outdir, floor, bkg_angle_cut=None):
    outdir.mkdir(parents=True, exist_ok=True)
    res = {"scenario": name, "score_cut": cut, "definition": {
        "lambda_half_window_gev": scan.SCENARIOS[name][0],
        "armenteros_veto": scan.BOXES.get(scan.SCENARIOS[name][1]),
        "photon_pair_vetoes_gev": {v: scan.VETO_WINDOWS[v] for v in scan.SCENARIOS[name][2]}}}
    ctP = ROOT.RooRealVar("ctP", "cos#theta_{p}", -1., 1.)
    mB = ROOT.RooRealVar("mB", "m(p#pi#gamma) [MeV]", 4700., 6500.)

    # Acceptance from PHSP (all events, never seen by the BDT).
    ph = frames["phsp"]
    m = mask(ph, name, cut, "signal")
    reco = ph.lb_cos_theta_p.to_numpy()[m]
    true = ph.lb_truth_cos_theta_p.to_numpy()[m]
    alphaG = ROOT.RooRealVar("alphaG", "alphaG", 0., -2., 2.)
    cs = [ROOT.RooRealVar(f"c{i}P", f"c{i}P", 0., -2., 2.) for i in range(1, 5)]
    acc = ROOT.dGoverdctPSigPdf("acc", "acceptance", ctP, alphaG, *cs)
    alphaG.setConstant(True)
    d_acc, h_acc = binned(ctP, reco, 100, -1., 1.)
    r = acc.fitTo(d_acc, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.SumW2Error(False))
    res["acceptance"] = {"status": r.status(), "n_candidates": int(m.sum()),
                         **{c.GetName(): (c.getVal(), c.getError()) for c in cs},
                         "chi2_ndf_100bins": None}
    frame = ctP.frame(ROOT.RooFit.Bins(100))
    d_acc.plotOn(frame); acc.plotOn(frame)
    res["acceptance"]["chi2_ndf_100bins"] = frame.chiSquare(4)
    h_true = ROOT.TH1D("h_true", "", 100, -1., 1.); h_true.FillN(len(true), np.ascontiguousarray(true, dtype=np.float64), np.ones(len(true)))
    c = ROOT.TCanvas("c", "", 800, 550); frame.SetTitle(f"PHSP acceptance, {name}"); frame.Draw()
    h_true.SetLineColor(ROOT.kRed); h_true.SetLineStyle(2); h_true.Draw("hist same")
    leg = ROOT.TLegend(0.15, 0.15, 0.55, 0.32); leg.SetBorderSize(0)
    leg.AddEntry(frame.getObject(0), "PHSP selected, reco cos#theta_{p}", "p")
    leg.AddEntry(frame.getObject(1), "Legendre-4 fit (dGoverdctPSigPdf, #alpha_{#gamma}=0)", "l")
    leg.AddEntry(h_true, "same candidates, true cos#theta_{p}", "l"); leg.Draw()
    c.SaveAs(str(outdir / "acceptance_phsp.png")); c.Close()
    for c_ in cs:
        c_.setConstant(True)

    # Closure on HELAMP signal (validation + test).
    sg = frames["signal"]
    keep, frac = heldout(sg, info, "signal")
    m = mask(sg, name, cut, "signal") & keep
    alphaG.setConstant(False); alphaG.setVal(0.)
    d_sig, _ = binned(ctP, sg.lb_cos_theta_p.to_numpy()[m], 100, -1., 1.)
    r = acc.fitTo(d_sig, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1))
    res["closure_helamp"] = {"status": r.status(), "n_candidates": int(m.sum()),
                             "alphaG": (alphaG.getVal(), alphaG.getError()),
                             "expected_abs": ALPHA_LAMBDA_GEN / ALPHA_LAMBDA_PDF}
    plot(ctP, d_sig, acc, outdir / "closure_helamp_costhetap.png",
         f"HELAMP closure: #alpha_{{#gamma}} = {alphaG.getVal():.4f} #pm {alphaG.getError():.4f}")
    for sign in (+1, -1):
        ms = m & (sg.lb_sign.to_numpy() == sign)
        d_s, _ = binned(ctP, sg.lb_cos_theta_p.to_numpy()[ms], 100, -1., 1.)
        acc.fitTo(d_s, ROOT.RooFit.PrintLevel(-1))
        res["closure_helamp"][f"alphaG_sign{sign:+d}"] = (alphaG.getVal(), alphaG.getError())
    alphaG.setVal(res["closure_helamp"]["alphaG"][0])

    # Signal mass shape (validation + test).
    massB = ROOT.RooRealVar("massBCB", "massBCB", 5620., 5400., 5800.)
    sigma = ROOT.RooRealVar("sigmaCB", "sigmaCB", 90., 10., 300.)
    aL = ROOT.RooRealVar("alphaLCB", "alphaLCB", 1.5, 0.1, 10.); nL = ROOT.RooRealVar("nL", "nL", 3., 0.1, 100.)
    aR = ROOT.RooRealVar("alphaRCB", "alphaRCB", 1.5, 0.1, 10.); nR = ROOT.RooRealVar("nR", "nR", 3., 0.1, 100.)
    cb = ROOT.RooCrystalBall("cb", "", mB, massB, sigma, aL, nL, aR, nR)
    d_m, _ = binned(mB, 1000. * sg.lb_mass.to_numpy()[m], 180, 4700., 6500.)
    r = cb.fitTo(d_m, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1))
    res["signal_mass"] = {"status": r.status(), **{v.GetName(): (v.getVal(), v.getError()) for v in (massB, sigma, aL, aR, nL, nR)}}
    plot(mB, d_m, cb, outdir / "signal_mass_dscb.png", f"HELAMP signal mass, {name}")
    # Gaussian alternative (used with --signal-model gaussian as a DSCB with tails at 10 sigma).
    gm = ROOT.RooRealVar("gmean", "gmean", 5620., 5400., 5800.)
    gs = ROOT.RooRealVar("gsigma", "gsigma", 80., 10., 300.)
    gauss = ROOT.RooGaussian("gauss", "", mB, gm, gs)
    r = gauss.fitTo(d_m, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1))
    fr = mB.frame(); d_m.plotOn(fr); gauss.plotOn(fr)
    res["signal_mass_gaussian"] = {"status": r.status(), "mean": (gm.getVal(), gm.getError()),
                                   "sigma": (gs.getVal(), gs.getError()), "chi2_ndf_180bins": fr.chiSquare(2)}
    plot(mB, d_m, gauss, outdir / "signal_mass_gaussian.png", f"HELAMP signal mass (Gaussian), {name}")

    # Background shapes: weighted non-matched Zbb + Zcc + Zss (validation + test).
    def background(score_cut):
        xs, cts, ws, raw = [], [], [], {}
        for b in BG:
            f = frames[b]
            keep, frac = heldout(f, info, b)
            mm = mask(f, name, score_cut, "background") & keep
            raw[b] = int(mm.sum())
            xs.append(1000. * f.lb_mass.to_numpy()[mm]); cts.append(f.lb_cos_theta_p.to_numpy()[mm])
            ws.append(f.weight.to_numpy()[mm] / frac)
        return np.concatenate(xs), np.concatenate(cts), np.concatenate(ws), raw
    # Mass slope from the final selection. The cos(theta_p) shape optionally from a
    # looser score with the same Lambda/Armenteros/veto cuts, for MC statistics.
    x, ct, w, raw = background(cut)
    angle_cut = cut if bkg_angle_cut is None else bkg_angle_cut
    _, ct_a, w_a, raw_a = background(angle_cut)
    slope = ROOT.RooRealVar("CombSlopenCombBkg", "", -1e-3, -0.1, 0.)
    expo = ROOT.RooExponential("expo", "", mB, slope)
    aPs = [ROOT.RooRealVar(f"aP{i}", "", 0., -100., 100.) for i in range(1, 5)]
    poly = ROOT.RooPolynomial("poly", "", ctP, ROOT.RooArgList(*aPs))
    # Weighted unbinned fits; weights rescaled to the raw count so errors reflect MC statistics.
    wn = w * len(w) / w.sum()
    d_bm, _ = binned(mB, x, 36, 4700., 6500., wn)
    r1 = expo.fitTo(d_bm, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.SumW2Error(True))
    wn_a = w_a * len(w_a) / w_a.sum()
    d_bc, _ = binned(ctP, ct_a, 10 if len(w_a) < 1000 else 20, -1., 1., wn_a)
    r2 = poly.fitTo(d_bc, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.SumW2Error(True))
    res["background_shape"] = {"raw_mc": raw, "angle_score_cut": angle_cut, "raw_mc_angle": raw_a,
                               "status": [r1.status(), r2.status()],
                               "CombSlopenCombBkg_per_MeV": (slope.getVal(), slope.getError()),
                               **{a.GetName(): (a.getVal(), a.getError()) for a in aPs}}
    plot(mB, d_bm, expo, outdir / "background_mass_exp.png", f"Zbb+Zcc+Zss (weighted, {sum(raw.values())} MC), {name}")
    plot(ctP, d_bc, poly, outdir / "background_costhetap_poly4.png",
         f"Zbb+Zcc+Zss cos#theta_{{p}} (score > {angle_cut}, {sum(raw_a.values())} MC), {name}")

    # Yields in the full fit range.
    S = float(sg.weight.to_numpy()[m].sum() / heldout(sg, info, "signal")[1])
    B = {}
    for b in BG:
        f = frames[b]
        keep, frac = heldout(f, info, b)
        mm = mask(f, name, cut, "background") & keep
        unit = f.weight.iloc[0] / frac
        B[b] = {"central": float(unit * mm.sum()), "conservative": float(unit * max(mm.sum(), floor)), "raw": int(mm.sum())}
    feed = {}
    for k in ("lambda_eta", "lambda_pi0"):
        f = frames[k]
        mm = mask(f, name, cut, "all")
        feed[k] = float(f.weight.to_numpy()[mm].sum())
    b_tot = sum(v["conservative"] for v in B.values())
    res["yields_fit_range"] = {"range_mev": [4700, 6500], "signal": S, "background": B,
                               "background_total_conservative": b_tot, "feed_down_not_in_model": feed,
                               "nData": S + b_tot, "fSig": S / (S + b_tot)}
    return res


def write_inputs(res, outdir, alpha_gen, signal_model="dscb"):
    a, sm, bg, y = res["acceptance"], dict(res["signal_mass"]), res["background_shape"], res["yields_fit_range"]
    if signal_model == "gaussian":
        # The macro's RooCrystalBall with both tails at 10 sigma equals the fitted Gaussian within +-10 sigma.
        g = res["signal_mass_gaussian"]
        sm.update({"massBCB": g["mean"], "sigmaCB": g["sigma"], "alphaLCB": (10., 0.), "alphaRCB": (10., 0.),
                   "nL": (100., 0.), "nR": (100., 0.)})
    fixed = [f"c{i}P = {a[f'c{i}P'][0]:+.5f} C L(-2 - 2)" for i in range(1, 5)]
    fixed += [f"aP{i} = {bg[f'aP{i}'][0]:+.4f} C L(-100 - 100)" for i in range(1, 5)]
    fixed += [f"alphaLCB = {sm['alphaLCB'][0]:.4f} C L(0.1 - 10)", f"alphaRCB = {sm['alphaRCB'][0]:.4f} C L(0.1 - 10)",
              f"massBCB = {sm['massBCB'][0]:.2f} C L(4500 - 6500) // [MeV/c^2]",
              f"nL = {sm['nL'][0]:.4f} C L(0.1 - 100)", f"nR = {sm['nR'][0]:.4f} C L(0.1 - 100)",
              f"sigmaCB = {sm['sigmaCB'][0]:.3f} C L(2 - 300) // [MeV/c^2]"]
    slope = bg["CombSlopenCombBkg_per_MeV"][0]
    head = (f"// FCC-ee v5 scenario {res['scenario']}, BDT score > {res['score_cut']}; signal mass model {signal_model}; derived by derive_fit_inputs.py\n"
            f"// nData (S+B, 4700-6500 MeV) = {y['nData']:.0f}; S = {y['signal']:.0f}; B = {y['background_total_conservative']:.0f}\n")
    gen = (head + "[Initial parameter values]\n\n"
           f"alphaG = {alpha_gen:.4f} C L(-2. - 2.)\nfSig = {y['fSig']:.5f} C L(0. - 1.)\n\n"
           f"CombSlopenCombBkg = {slope:.6g} C L(-0.1 - 0)\n\n" + "\n".join(fixed) + "\n")
    fit = (head + "[Initial parameter values]\n\n"
           f"alphaG = 0.1  L(-2. - 2.)\nfSig = {0.8 * y['fSig']:.5f} L(0. - 1.)\n\n"
           f"CombSlopenCombBkg = {0.5 * slope:.6g}  L(-0.1 - 0)\n\n" + "\n".join(fixed) + "\n")
    (outdir / "Lb2LG_ForGeneration.input").write_text(gen)
    (outdir / "Lb2LG.input").write_text(fit)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--score-cut", type=float, default=0.99684)
    ap.add_argument("--scenarios", default=",".join(scan.SCENARIOS))
    ap.add_argument("--alpha-gen", type=float, default=None,
                    help="alpha_gamma for toy generation; default: sign of the HELAMP closure x 1.0")
    ap.add_argument("--floor-events", type=float, default=3.0)
    ap.add_argument("--signal-model", choices=("dscb", "gaussian"), default="dscb")
    ap.add_argument("--bkg-angle-score-cut", type=float, default=None,
                    help="BDT score for the background cos(theta_p) shape (default: the final cut)")
    ap.add_argument("--cache-dir", type=Path, default=Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables"))
    args = ap.parse_args()
    args.output_dir = args.output_dir.resolve()  # compile_pdf changes directory
    compile_pdf(args.output_dir / "build")
    frames, info = {}, {}
    for s in ("signal", "phsp") + BG + ("lambda_eta", "lambda_pi0"):
        frames[s], info[s] = tables.load_sample(s, workers=32, cache_dir=args.cache_dir)
    summary = {}
    for name in args.scenarios.split(","):
        res = fit_scenario(name, frames, info, args.score_cut, args.output_dir / name, args.floor_events,
                           args.bkg_angle_score_cut)
        alpha_gen = args.alpha_gen if args.alpha_gen is not None else float(np.sign(res["closure_helamp"]["alphaG"][0]))
        res["alpha_gen_for_toys"] = alpha_gen
        res["signal_model_for_toys"] = args.signal_model
        write_inputs(res, args.output_dir / name, alpha_gen, args.signal_model)
        (args.output_dir / name / "fit_inputs.json").write_text(json.dumps(res, indent=1) + "\n")
        summary[name] = res
        a = res["acceptance"]; cl = res["closure_helamp"]; y = res["yields_fit_range"]
        print(f"[{name}] acceptance c1..c4 = " + ", ".join(f"{a[f'c{i}P'][0]:+.4f}" for i in range(1, 5))
              + f" (chi2/ndf {a['chi2_ndf_100bins']:.2f}); closure alphaG = {cl['alphaG'][0]:+.4f} +- {cl['alphaG'][1]:.4f}"
              f" (expect |{cl['expected_abs']:.3f}|); sigmaCB = {res['signal_mass']['sigmaCB'][0]:.1f} MeV; "
              f"slope = {res['background_shape']['CombSlopenCombBkg_per_MeV'][0]:.3g}/MeV; "
              f"S = {y['signal']:.4g}, B = {y['background_total_conservative']:.4g}, fSig = {y['fSig']:.3f}", flush=True)
    (args.output_dir / "fit_inputs_summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
