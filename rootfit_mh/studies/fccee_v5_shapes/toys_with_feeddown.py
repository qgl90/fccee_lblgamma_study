#!/usr/bin/env python3
"""alpha_gamma toys with the Lambda_b -> Lambda eta(gamma gamma) feed-down as a third component.

The two-component model is rebuilt from the rootfit_mh macro (Lb2LGamma (1).C) with the
same PDF classes and parameters: signal = RooCrystalBall(m) x dGoverdctPSigPdf(cos theta_p),
combinatorial = RooExponential(m) x RooPolynomial_4(cos theta_p), with fit start values
alphaG = 0.1, fSig = 0.8 x true, slope = 0.5 x true as in Lb2LG.input. Parameters come from
derive_fit_inputs.py (fit_inputs.json). The feed-down is factorised (its m-cos theta_p
correlation is -0.0003): DSCB + flat in m and RooPolynomial_4 in cos theta_p, fitted by
derive_feeddown_template.py to the forced Lambda eta sample after the same selection, with its
expected yield. Configurations:
  ref           generate S+B only, fit S+B (validates this driver against the macro toys)
  eta_ignored   generate S+B+eta, fit S+B (bias from leaving the feed-down out)
  eta_free      generate S+B+eta, fit S+B+eta with the eta shape fixed and f_eta free
  eta_fixed     as eta_free with f_eta fixed to its expected value
  eta_template  generate the feed-down from the 2D MC histogram, fit with the parametric shape
nData is fixed (no Poisson), as in the macro; the component split is multinomial.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import shutil
import time

import numpy as np

REPO = Path(__file__).resolve().parents[3]
CONFIGS = ("ref", "eta_ignored", "eta_free", "eta_fixed", "eta_template")


def compile_pdf(build):
    import ROOT
    build.mkdir(parents=True, exist_ok=True)
    for ext in ("h", "cxx"):
        shutil.copy(REPO / f"rootfit_mh/dGoverdctPSigPdf (1).{ext}", build / f"dGoverdctPSigPdf.{ext}")
    ROOT.gSystem.Load("libRooFit"); ROOT.gSystem.ChangeDirectory(str(build))
    ROOT.gROOT.ProcessLine(f'.L {build / "dGoverdctPSigPdf.cxx"}+')


def build_model(ROOT, fi, fd, template_file=None):
    """Returns (workspace-like dict of objects). All shape parameters constant."""
    R = ROOT
    o = {}
    mB = o["mB"] = R.RooRealVar("mB", "m(L Gamma)", 4700., 6500., "MeV/c^{2}")
    ctP = o["ctP"] = R.RooRealVar("ctP", "ctP", -1., 1.)
    sm = fi["signal_mass"]
    c = lambda n, v: R.RooRealVar(n, n, v)  # noqa: E731  constant (no range)
    o["sig_m_pars"] = [c(k, sm[k][0]) for k in ("massBCB", "sigmaCB", "alphaLCB", "nL", "alphaRCB", "nR")]
    msig = o["MSigPdf"] = R.RooCrystalBall("MSigPdf", "", mB, *o["sig_m_pars"])
    acc = fi["acceptance"]
    o["cP"] = [c(f"c{i}P", acc[f"c{i}P"][0]) for i in range(1, 5)]
    o["alphaG"] = R.RooRealVar("alphaG", "alphaG", fi["alpha_gen_for_toys"], -2., 2.)
    asig = o["dGSigPdf"] = R.dGoverdctPSigPdf("dGSigPdf", "", ctP, o["alphaG"], *o["cP"])
    o["sigPdf"] = R.RooProdPdf("sigPdf", "", R.RooArgList(msig, asig))
    bs = fi["background_shape"]
    o["slope"] = R.RooRealVar("CombSlopenCombBkg", "", bs["CombSlopenCombBkg_per_MeV"][0], -0.1, 0.)
    o["MCombPdf"] = R.RooExponential("MCombPdf", "", mB, o["slope"])
    o["aP"] = [c(f"aP{i}", bs[f"aP{i}"][0]) for i in range(1, 5)]
    o["angularCombPdf"] = R.RooPolynomial("angularCombPdf", "", ctP, R.RooArgList(*o["aP"]))
    o["combPdf"] = R.RooProdPdf("combPdf", "", R.RooArgList(o["MCombPdf"], o["angularCombPdf"]))
    pm, pc = fd["parametric"]["mass"], fd["parametric"]["ctp"]
    o["eta_m_pars"] = [c(k, pm[k][0]) for k in ("massE", "sigmaE", "alphaLE", "nLE", "alphaRE", "nRE")]
    o["MEtaCB"] = R.RooCrystalBall("MEtaCB", "", mB, *o["eta_m_pars"])
    o["MEtaFlat"] = R.RooPolynomial("MEtaFlat", "", mB, R.RooArgList())
    o["fFlatE"] = c("fFlatE", pm["fFlatE"][0])
    o["MEtaPdf"] = R.RooAddPdf("MEtaPdf", "", R.RooArgList(o["MEtaFlat"], o["MEtaCB"]), R.RooArgList(o["fFlatE"]))
    o["eP"] = [c(f"eP{i}", pc[f"eP{i}"][0]) for i in range(1, 5)]
    o["angularEtaPdf"] = R.RooPolynomial("angularEtaPdf", "", ctP, R.RooArgList(*o["eP"]))
    o["etaPdf"] = R.RooProdPdf("etaPdf", "", R.RooArgList(o["MEtaPdf"], o["angularEtaPdf"]))
    if template_file:
        f = R.TFile.Open(template_file); h = f.Get("h2_lambda_eta"); h.SetDirectory(0); f.Close()
        o["h2"] = h
        o["etaHist"] = R.RooDataHist("etaHist", "", R.RooArgList(mB, ctP), h)
        o["etaTemplatePdf"] = R.RooHistPdf("etaTemplatePdf", "", R.RooArgSet(mB, ctP), o["etaHist"])
    return o


def run_chunk(task):
    cfg, seed, ntoys, fi_path, fd_path, build = task
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.gSystem.Load("libRooFit"); ROOT.gSystem.Load(str(Path(build) / "dGoverdctPSigPdf_cxx.so"))
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    ROOT.RooRandom.randomGenerator().SetSeed(seed)
    fi, fd = json.loads(Path(fi_path).read_text()), json.loads(Path(fd_path).read_text())
    o = build_model(ROOT, fi, fd, fd["root_file"] if cfg == "eta_template" else None)
    y = fi["yields_fit_range"]
    S, B = y["signal"], y["background_total_conservative"]
    E = 0. if cfg == "ref" else fd["expected_yield"]
    n = S + B + E
    fs_true, fe_true, a_true, k_true = S / n, E / n, fi["alpha_gen_for_toys"], fi["background_shape"]["CombSlopenCombBkg_per_MeV"][0]
    fSig = ROOT.RooRealVar("fSig", "fSig", fs_true, 0., 1.)
    fEta = ROOT.RooRealVar("fEta", "fEta", fe_true, 0., 1.)
    obs = ROOT.RooArgSet(o["mB"], o["ctP"])
    if cfg == "ref":
        gen = ROOT.RooAddPdf("gen", "", ROOT.RooArgList(o["sigPdf"], o["combPdf"]), ROOT.RooArgList(fSig))
    else:
        eta_gen = o["etaTemplatePdf"] if cfg == "eta_template" else o["etaPdf"]
        gen = ROOT.RooAddPdf("gen", "", ROOT.RooArgList(o["sigPdf"], eta_gen, o["combPdf"]), ROOT.RooArgList(fSig, fEta))
    if cfg in ("ref", "eta_ignored"):
        fit = ROOT.RooAddPdf("fit", "", ROOT.RooArgList(o["sigPdf"], o["combPdf"]), ROOT.RooArgList(fSig))
    else:
        fit = ROOT.RooAddPdf("fit", "", ROOT.RooArgList(o["sigPdf"], o["etaPdf"], o["combPdf"]), ROOT.RooArgList(fSig, fEta))
    rows = []
    for _ in range(ntoys):
        o["alphaG"].setVal(a_true); fSig.setVal(fs_true); fEta.setVal(fe_true); o["slope"].setVal(k_true)
        data = gen.generate(obs, int(round(n)))
        o["alphaG"].setVal(0.1); fSig.setVal(0.8 * fs_true); o["slope"].setVal(0.5 * k_true)
        fEta.setVal(0.8 * fe_true if cfg in ("eta_free", "eta_template") else fe_true)
        fEta.setConstant(cfg == "eta_fixed")
        t0 = time.time()
        r = fit.fitTo(data, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.Minos(False))
        rows.append({"status": r.status(), "covQual": r.covQual(), "seconds": time.time() - t0,
                     "alphaG": (o["alphaG"].getVal(), o["alphaG"].getError()),
                     "fSig": (fSig.getVal(), fSig.getError()), "fEta": (fEta.getVal(), fEta.getError()),
                     "slope": (o["slope"].getVal(), o["slope"].getError())})
        data.Delete() if hasattr(data, "Delete") else None
    return {"cfg": cfg, "seed": seed, "nData": n, "true": {"alphaG": a_true, "fSig": fs_true, "fEta": fe_true, "slope": k_true},
            "toys": rows}


def summarise(chunks):
    toys = [t for c in chunks for t in c["toys"]]
    tr = chunks[0]["true"]
    ok = [t for t in toys if t["status"] == 0]
    out = {"nData": chunks[0]["nData"], "true": tr, "toys": len(toys), "status0": len(ok)}
    for p in ("alphaG", "fSig", "fEta", "slope"):
        v = np.array([t[p][0] for t in ok]); e = np.array([t[p][1] for t in ok])
        if np.all(e == 0):
            continue
        pull = (v - tr[p]) / e
        out[p] = {"mean_fit": float(v.mean()), "bias": float(v.mean() - tr[p]), "bias_error": float(v.std(ddof=1) / np.sqrt(len(v))),
                  "rms_fit": float(v.std(ddof=1)), "mean_error": float(e.mean()),
                  "pull_mean": float(pull.mean()), "pull_mean_error": float(pull.std(ddof=1) / np.sqrt(len(v))),
                  "pull_width": float(pull.std(ddof=1)), "pull_width_error": float(pull.std(ddof=1) / np.sqrt(2 * (len(v) - 1)))}
    out["median_fit_seconds"] = float(np.median([t["seconds"] for t in toys]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", type=Path, required=True, help="fit_inputs.json of derive_fit_inputs.py")
    ap.add_argument("--feeddown", type=Path, required=True, help="feeddown_lambda_eta.json of derive_feeddown_template.py")
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--configs", default=",".join(CONFIGS))
    ap.add_argument("--toys", type=int, default=64)
    ap.add_argument("--per-job", type=int, default=2)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--seed", type=int, default=5000)
    args = ap.parse_args()
    out = args.output_dir.resolve(); out.mkdir(parents=True, exist_ok=True)
    args.inputs, args.feeddown = args.inputs.resolve(), args.feeddown.resolve()  # compile_pdf changes directory
    build = out / "build"
    compile_pdf(build)
    tasks = []
    for ic, cfg in enumerate(args.configs.split(",")):
        for j in range(0, args.toys, args.per_job):
            tasks.append((cfg, args.seed + 1000 * ic + j, min(args.per_job, args.toys - j), str(args.inputs.resolve()),
                          str(args.feeddown.resolve()), str(build)))
    res = {}
    with ProcessPoolExecutor(args.workers, mp_context=mp.get_context("spawn")) as ex:
        for ch in ex.map(run_chunk, tasks):
            res.setdefault(ch["cfg"], []).append(ch)
    summary = {"inputs": str(args.inputs.resolve()), "feeddown": str(args.feeddown.resolve()), "configs": {}}
    for cfg, chunks in res.items():
        (out / f"toys_{cfg}.json").write_text(json.dumps(chunks) + "\n")
        summary["configs"][cfg] = s = summarise(chunks)
        a = s.get("alphaG", {})
        print(f"{cfg:13s} nData {s['nData']:.0f} toys {s['toys']} ok {s['status0']}: alphaG {a.get('mean_fit', np.nan):.4f} "
              f"bias {a.get('bias', np.nan):+.4f}+-{a.get('bias_error', np.nan):.4f} sigma {a.get('mean_error', np.nan):.4f} "
              f"rms {a.get('rms_fit', np.nan):.4f} pull {a.get('pull_mean', np.nan):+.2f}/{a.get('pull_width', np.nan):.2f}", flush=True)
    (out / "feeddown_toy_summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
