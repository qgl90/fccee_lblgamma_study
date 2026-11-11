#!/usr/bin/env python3
"""Fit and draw one generated Lb2LGamma toy with the macro's own model, with legends and pulls.

Rebuilds the model of rootfit_mh/Lb2LGamma (1).C exactly (same classes, observable
ranges, and parameters read with RooArgSet::readFromFile from the same .input
files): signal RooCrystalBall(mB) x dGoverdctPSigPdf(ctP), combinatorial
RooExponential(mB) x RooPolynomial(ctP), RooAddPdf with fSig. The toy dataset is
the macro's single-toy sample (plots/Toys_Results.txt). alphaG, fSig and the
exponential slope float, as in the macro. The fitted values are compared with the
macro's own fit of the same sample (plots/Toys_Results.output) as a cross-check.
"""
import argparse
import json
from pathlib import Path
import re
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
SRC = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.size": 11, "legend.fontsize": 9})


def build(work):
    work.mkdir(parents=True, exist_ok=True)
    shutil.copy(SRC / "dGoverdctPSigPdf (1).h", work / "dGoverdctPSigPdf.h")
    shutil.copy(SRC / "dGoverdctPSigPdf (1).cxx", work / "dGoverdctPSigPdf.cxx")
    ROOT.gSystem.Load("libRooFit")
    ROOT.gSystem.ChangeDirectory(str(work))
    ROOT.gROOT.ProcessLine(f'.L {work / "dGoverdctPSigPdf.cxx"}+')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--toy-dir", type=Path, required=True, help="run_fccee_toys.sh output folder")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--window", type=float, nargs=2, default=(5387., 5852.), help="signal region of the macro (plotTheFitPaper)")
    args = ap.parse_args()
    plots = (args.toy_dir / "plots").resolve()
    args.output = args.output.resolve()
    build(args.output.parent / "build_toy_example")

    mB = ROOT.RooRealVar("mB", "m(L Gamma)", 4700., 6500., "MeV/c^{2}")
    ctP = ROOT.RooRealVar("ctP", "ctP", -1., 1.)
    v = {n: ROOT.RooRealVar(n, n, 0., -1e3, 1e4) for n in
         ("sigmaCB", "massBCB", "alphaLCB", "alphaRCB", "nL", "nR", "CombSlopenCombBkg",
          "c1P", "c2P", "c3P", "c4P", "aP1", "aP2", "aP3", "aP4", "alphaG", "fSig")}
    msig = ROOT.RooCrystalBall("MSigPdf", "", mB, v["massBCB"], v["sigmaCB"], v["alphaLCB"], v["nL"], v["alphaRCB"], v["nR"])
    mcomb = ROOT.RooExponential("MCombPdf", "", mB, v["CombSlopenCombBkg"])
    asig = ROOT.dGoverdctPSigPdf("dGSigPdf", "", ctP, v["alphaG"], v["c1P"], v["c2P"], v["c3P"], v["c4P"])
    acomb = ROOT.RooPolynomial("angularCombPdf", "", ctP, ROOT.RooArgList(v["aP1"], v["aP2"], v["aP3"], v["aP4"]))
    sig = ROOT.RooProdPdf("sigPdf", "", ROOT.RooArgList(msig, asig))
    comb = ROOT.RooProdPdf("combPdf", "", ROOT.RooArgList(mcomb, acomb))
    model = ROOT.RooAddPdf("Lb2LGammaPdfToFit", "", ROOT.RooArgList(sig, comb), v["fSig"])
    params = model.getParameters(ROOT.RooArgSet(mB, ctP))
    params.readFromFile(str(plots / "Lb2LG_ForGeneration.input"), "READ", "Initial parameter values")
    truth = {n: x.getVal() for n, x in v.items()}
    params.readFromFile(str(plots / "Lb2LG.input"), "READ", "Initial parameter values")
    data = ROOT.RooDataSet.read(str(plots / "Toys_Results.txt"), ROOT.RooArgList(mB, ctP))
    res = model.fitTo(data, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1))
    fitted = {n: (v[n].getVal(), v[n].getError()) for n in ("alphaG", "fSig", "CombSlopenCombBkg")}
    macro = {}
    for line in (plots / "Toys_Results.output").read_text().splitlines():
        mm = re.match(r"Toy 0 Fitted (\w+) = ([-\d.e+]+) \+/- ([-\d.e+]+)", line)
        if mm:
            macro[mm.group(1)] = (float(mm.group(2)), float(mm.group(3)))

    arr = np.array([[data.get(i).getRealValue("mB"), data.get(i).getRealValue("ctP")] for i in range(data.numEntries())])
    n = len(arr); fs = v["fSig"].getVal()

    def curve(pdf, var, xs, normset):
        out = []
        for x in xs:
            var.setVal(x); out.append(pdf.getVal(normset))
        return np.array(out)

    fig = plt.figure(figsize=(15, 5.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[3, 1], hspace=0.05)
    # Mass projection.
    mb_bins = np.linspace(4700, 6500, 61); w = mb_bins[1] - mb_bins[0]; xs = np.linspace(4700, 6500, 400)
    s_m = curve(msig, mB, xs, ROOT.RooArgSet(mB)); c_m = curve(mcomb, mB, xs, ROOT.RooArgSet(mB))
    # Signal-window fractions of each component for the restricted angle plot.
    mB.setRange("win", *args.window)
    fsw = msig.createIntegral(ROOT.RooArgSet(mB), ROOT.RooFit.NormSet(ROOT.RooArgSet(mB)), ROOT.RooFit.Range("win")).getVal()
    fcw = mcomb.createIntegral(ROOT.RooArgSet(mB), ROOT.RooFit.NormSet(ROOT.RooArgSet(mB)), ROOT.RooFit.Range("win")).getVal()
    ct_bins = np.linspace(-1, 1, 21); wc = ct_bins[1] - ct_bins[0]; xc = np.linspace(-1, 1, 200)
    s_c = curve(asig, ctP, xc, ROOT.RooArgSet(ctP)); c_c = curve(acomb, ctP, xc, ROOT.RooArgSet(ctP))
    panels = [("mB", arr[:, 0], mb_bins, xs, n * w * fs * s_m, n * w * (1 - fs) * c_m, r"$m(p\pi\gamma)$ [MeV]", "full fit range"),
              ("ctP", arr[:, 1], ct_bins, xc, n * wc * fs * s_c, n * wc * (1 - fs) * c_c, r"$\cos\theta_p$", "4.7–6.5 GeV"),
              ("ctPwin", arr[(arr[:, 0] >= args.window[0]) & (arr[:, 0] <= args.window[1]), 1], ct_bins, xc,
               n * wc * fs * fsw * s_c, n * wc * (1 - fs) * fcw * c_c, r"$\cos\theta_p$",
               f"{args.window[0] / 1000:.2f}–{args.window[1] / 1000:.2f} GeV")]
    for i, (tag, x, bins, grid, sc, cc, xl, rng) in enumerate(panels):
        ax = fig.add_subplot(gs[0, i]); axp = fig.add_subplot(gs[1, i], sharex=ax)
        h, _ = np.histogram(x, bins); c = 0.5 * (bins[1:] + bins[:-1])
        ax.errorbar(c, h, yerr=np.sqrt(h), fmt="o", ms=3, color="black", label=f"toy data ({len(x):,})")
        ax.plot(grid, sc + cc, color="#1f4e9c", lw=2, label="total fit")
        ax.plot(grid, sc, color="#c0392b", lw=1.6, ls="--", label=r"signal: Gauss/DSCB $\times\,(1-\alpha_\gamma\alpha_\Lambda\cos\theta_p)\,\varepsilon$")
        ax.plot(grid, cc, color="#555555", lw=1.6, ls=":", label="combinatorial: exp $\\times$ poly4")
        ax.set_ylabel("Candidates / bin"); ax.set_title(rng, fontsize=10); ax.tick_params(labelbottom=False)
        ax.set_ylim(0, 1.35 * h.max())
        model_at = np.interp(c, grid, sc + cc)
        axp.bar(c, (h - model_at) / np.sqrt(np.maximum(h, 1)), width=bins[1] - bins[0], color="#999999")
        axp.axhline(0, color="k", lw=0.8); axp.set(xlabel=xl, ylabel="pull", ylim=(-4, 4))
        if i == 0:
            ax.legend(frameon=False, loc="upper right", fontsize=8)
    a = fitted["alphaG"]
    fig.suptitle(f"One toy, fitted with the macro's model: $\\alpha_\\gamma$ = {a[0]:.4f} ± {a[1]:.4f} (generated {truth['alphaG']:.2f}), "
                 f"$f_{{sig}}$ = {fitted['fSig'][0]:.4f} ± {fitted['fSig'][1]:.4f} (generated {truth['fSig']:.4f})", fontsize=11)
    fig.savefig(args.output, dpi=150, bbox_inches="tight"); plt.close(fig)
    summary = {"toy_dir": str(args.toy_dir), "fit_status": res.status(), "fitted": fitted, "macro_fit_same_toy": macro,
               "generated": {k: truth[k] for k in ("alphaG", "fSig", "CombSlopenCombBkg")}, "n_events": n,
               "window_fractions": {"signal": fsw, "combinatorial": fcw}}
    args.output.with_suffix(".json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
