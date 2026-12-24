#!/usr/bin/env python3
"""Per-calorimeter-design toy inputs for the alpha_gamma fit (calo_emulation.h).

Starts from the reference inputs of derive_fit_inputs.py (fit_inputs.json) and
derive_feeddown_template.py (feeddown/feeddown_lambda_eta.json), and replaces only
what a calorimeter design changes, measured on the same Stage-2 events
(config/studies/lbgamma_v5_calo_100k.yaml) with the same selection
(scan_v5_stage2_fom.selected, BDT score > cut):

  signal mass   DSCB fitted to lb_mass_calo_<design> of truth-matched HELAMP
                candidates (validation + test partitions, production split key)
  signal yield  reference S x N(4.7-6.5 GeV, design) / N(4.7-6.5 GeV, nominal lb_mass)
  Lambda eta    DSCB + flat refitted to lb_mass_calo_<design>; yield scaled the same way
Unchanged by assumption (recorded in the output): acceptance c1..c4 (cos theta_p is
built from tracks and the nominal photon), combinatorial Zqq shapes and yields (their
per-design content needs a Stage-1 rerun of the central samples), BDT score.
"nominal" re-derives everything from lb_mass on these events as a closure check.
"""
import argparse
import copy
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
sys.path.insert(0, str(HERE))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

M_RANGE = (4700., 6500.)


def load(stage2_dir, designs, workers):
    extra = [f"lb_mass_calo_{d}" for d in designs]
    tables.BRANCHES = tables.BRANCHES + [b for b in extra if b not in tables.BRANCHES]  # inherited by fork workers
    frames, info = {}, {}
    for s in ("signal", "lambda_eta", "lambda_pi0"):
        frames[s], info[s] = tables.load_sample(s, stage2_dir=stage2_dir, workers=workers, cache_dir=None)
    return frames, info


def masses(frame, design):
    col = "lb_mass" if design == "nominal" else f"lb_mass_calo_{design}"
    return 1000. * frame[col].to_numpy()


def in_range(m):
    return (m > M_RANGE[0]) & (m < M_RANGE[1])


def fit_dscb(ROOT, m, outpng, title):
    mB = ROOT.RooRealVar("mB", "m(p#pi#gamma) [MeV]", *M_RANGE)
    massB = ROOT.RooRealVar("massBCB", "", 5620., 5400., 5800.)
    sigma = ROOT.RooRealVar("sigmaCB", "", 90., 10., 300.)
    aL = ROOT.RooRealVar("alphaLCB", "", 1.5, 0.1, 10.); nL = ROOT.RooRealVar("nL", "", 3., 0.1, 100.)
    aR = ROOT.RooRealVar("alphaRCB", "", 1.5, 0.1, 10.); nR = ROOT.RooRealVar("nR", "", 3., 0.1, 100.)
    cb = ROOT.RooCrystalBall("cb", "", mB, massB, sigma, aL, nL, aR, nR)
    h = ROOT.TH1D(f"h_{abs(hash(outpng))}", "", 180, *M_RANGE)
    h.FillN(len(m), np.ascontiguousarray(m, dtype=np.float64), np.ones(len(m)))
    d = ROOT.RooDataHist("d", "", ROOT.RooArgList(mB), h)
    r = cb.fitTo(d, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1))
    fr = mB.frame(ROOT.RooFit.Title(title)); d.plotOn(fr); cb.plotOn(fr)
    chi2 = fr.chiSquare(6)
    c = ROOT.TCanvas("c", "", 800, 550); fr.Draw(); c.SaveAs(str(outpng)); c.Close()
    return {"status": r.status(), "chi2_ndf_180bins": chi2,
            **{v.GetName(): (v.getVal(), v.getError()) for v in (massB, sigma, aL, aR, nL, nR)}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage2-dir", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True, help="directory with fit_inputs.json and feeddown/")
    ap.add_argument("--designs-config", type=Path, default=REPO / "config/lb_reco_v5_calo_designs.json")
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()
    out = args.output_dir.resolve(); out.mkdir(parents=True, exist_ok=True)
    ref = json.loads((args.reference / "fit_inputs.json").read_text())
    ref_fd = json.loads((args.reference / "feeddown/feeddown_lambda_eta.json").read_text())
    designs = [d["name"] for d in json.loads(args.designs_config.read_text())["calo_designs"]]
    frames, info = load(args.stage2_dir.resolve(), designs, args.workers)
    scen, cut = ref["scenario"], ref["score_cut"]

    import ROOT
    ROOT.gROOT.SetBatch(True)
    from derive_feeddown_template import fit_parametric
    sg, eta = frames["signal"], frames["lambda_eta"]
    sel_sg = (scan.selected(sg, scen) & (sg.v5_bdt_score > cut).to_numpy()
              & (sg.lb_truth_matched == 1).to_numpy() & sg.v5_bdt_split.isin([1, 2]).to_numpy())
    sel_eta = scan.selected(eta, scen) & (eta.v5_bdt_score > cut).to_numpy()
    n_sg0 = in_range(masses(sg, "nominal")[sel_sg]).sum(); n_eta0 = in_range(masses(eta, "nominal")[sel_eta]).sum()
    summary = {"stage2_dir": str(args.stage2_dir.resolve()), "reference": str(args.reference.resolve()),
               "selected_signal_candidates": int(sel_sg.sum()), "selected_lambda_eta_candidates": int(sel_eta.sum()),
               "unchanged": ["acceptance", "background_shape", "background yields", "BDT score"], "designs": {}}
    for d in ["nominal"] + designs:
        dd = out / d; dd.mkdir(exist_ok=True); (dd / "feeddown").mkdir(exist_ok=True)
        ms = masses(sg, d)[sel_sg]; ms = ms[in_range(ms)]
        me_all = masses(eta, d)[sel_eta]; ok = in_range(me_all)
        me, ce = me_all[ok], eta.lb_cos_theta_p.to_numpy()[sel_eta][ok]
        res = copy.deepcopy(ref)
        res["signal_mass"] = fit_dscb(ROOT, ms, dd / "signal_mass_dscb.png", f"HELAMP signal, design {d}")
        s_ratio, e_ratio = len(ms) / n_sg0, len(me) / n_eta0
        y = res["yields_fit_range"]
        y["signal"] = ref["yields_fit_range"]["signal"] * s_ratio
        y["nData"] = y["signal"] + y["background_total_conservative"]; y["fSig"] = y["signal"] / y["nData"]
        res["calo_design"] = {"name": d, "signal_in_range_ratio": s_ratio, "lambda_eta_in_range_ratio": e_ratio,
                              "signal_candidates": int(len(ms)), "lambda_eta_candidates": int(len(me))}
        fd = copy.deepcopy(ref_fd)
        fd["parametric"] = fit_parametric(ROOT, me, ce, dd / "feeddown", "lambda_eta")
        fd["expected_yield"] = ref_fd["expected_yield"] * e_ratio
        fd["calo_design"] = d
        (dd / "fit_inputs.json").write_text(json.dumps(res, indent=1) + "\n")
        (dd / "feeddown/feeddown_lambda_eta.json").write_text(json.dumps(fd, indent=1) + "\n")
        from derive_fit_inputs import write_inputs
        write_inputs(res, dd, res["alpha_gen_for_toys"], "dscb")
        sm = res["signal_mass"]
        summary["designs"][d] = {"sigmaCB": sm["sigmaCB"][0], "massBCB": sm["massBCB"][0], "chi2_ndf": sm["chi2_ndf_180bins"],
                                 "status": sm["status"], "signal_in_range_ratio": s_ratio,
                                 "lambda_eta_in_range_ratio": e_ratio, "fSig": y["fSig"], "nData": y["nData"],
                                 "lambda_eta_mass_chi2_ndf": fd["parametric"]["mass"]["chi2_ndf"]}
        print(f"{d:13s} sigmaCB {sm['sigmaCB'][0]:6.1f} MeV (status {sm['status']}, chi2/ndf {sm['chi2_ndf_180bins']:.1f}); "
              f"S ratio {s_ratio:.3f}; Lambda eta ratio {e_ratio:.3f}; fSig {y['fSig']:.4f}", flush=True)
    (out / "design_inputs_summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
