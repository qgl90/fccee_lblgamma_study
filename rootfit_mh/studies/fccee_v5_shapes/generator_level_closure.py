#!/usr/bin/env python3
"""Generator-level vs reconstruction-level alpha_gamma closure for the PHSP acceptance model.

1. Generator level, before any reconstruction: the helicity angle of every generated
   direct Lb -> Lambda(p pi) gamma decay in the Stage-0 EDM4hep chunks (repository code
   study_cos_theta_p.generated_angles), fitted with the unchanged dGoverdctPSigPdf with a
   flat acceptance (c1..c4 = 0) and alphaG free. HELAMP Physics gives the reference value
   the PDF (alpha_Lambda = 0.754) assigns to this generator; PHSP must give 0.
2. Reconstruction level (from derive_fit_inputs.py): selected HELAMP signal fitted with the
   Legendre acceptance derived from selected PHSP, per selection scenario.
If the acceptance model is correct, both agree within errors. Expected for |alpha_gamma| = 1
with the generator's alpha_Lambda = 0.642: 0.642 / 0.754 = 0.852.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import glob
import json
from pathlib import Path
import shutil
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
STAGE0 = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks"
SAMPLES = {"physics": "Lb2LambdaGammaPhysics", "phsp": "Lb2LambdaGamma"}


def angles(path):
    from study_cos_theta_p import generated_angles
    rows = generated_angles(Path(path), 10_000_000)
    return np.array([[r[2], r[3]] for r in rows], dtype=np.float64)


def fit(values, label, outdir):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ctP = ROOT.RooRealVar("ctP", "cos#theta_{p} (generated)", -1., 1.)
    alphaG = ROOT.RooRealVar("alphaG", "alphaG", 0., -2., 2.)
    cs = [ROOT.RooRealVar(f"c{i}P", f"c{i}P", 0.) for i in range(1, 5)]
    for c in cs:
        c.setConstant(True)
    pdf = ROOT.dGoverdctPSigPdf("gen", "", ctP, alphaG, *cs)
    h = ROOT.TH1D(f"h_{label}", "", 200, -1., 1.)
    h.FillN(len(values), np.ascontiguousarray(values), np.ones(len(values)))
    data = ROOT.RooDataHist(f"d_{label}", "", ROOT.RooArgList(ctP), h)
    r = pdf.fitTo(data, ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1))
    c = ROOT.TCanvas("c", "", 800, 550)
    fr = ctP.frame(ROOT.RooFit.Bins(50), ROOT.RooFit.Title(f"{label}: generated, #alpha_{{#gamma}} = {alphaG.getVal():.4f} #pm {alphaG.getError():.4f}"))
    data.plotOn(fr, ROOT.RooFit.Binning(50)); pdf.plotOn(fr); fr.Draw(); c.SaveAs(str(outdir / f"generator_level_{label}.png")); c.Close()
    return {"status": r.status(), "n": int(len(values)), "alphaG": (alphaG.getVal(), alphaG.getError())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--inputs", type=Path, required=True, help="fit_inputs_summary.json of derive_fit_inputs.py")
    ap.add_argument("--max-chunks", type=int, default=0)
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()
    args.output_dir = args.output_dir.resolve(); args.inputs = args.inputs.resolve()  # ROOT changes directory
    args.output_dir.mkdir(parents=True, exist_ok=True)
    gen = {}
    for name, stem in SAMPLES.items():
        cache = args.output_dir / f"generated_angles_{name}.npy"
        files = sorted(glob.glob(f"{STAGE0}/{stem}_nev1000000_chunk*_IDEA_edm4hep.root"))[: args.max_chunks or None]
        if cache.exists():
            arr = np.load(cache)
        else:
            with ProcessPoolExecutor(args.workers) as ex:
                arr = np.concatenate(list(ex.map(angles, files)))
            np.save(cache, arr)
        gen[name] = {"files": len(files), "array": arr}
        print(f"[{name}] {len(files)} chunks, {len(arr):,} generated decays", flush=True)

    import ROOT
    build = args.output_dir / "build"; build.mkdir(exist_ok=True)
    for ext in ("h", "cxx"):
        shutil.copy(REPO / f"rootfit_mh/dGoverdctPSigPdf (1).{ext}", build / f"dGoverdctPSigPdf.{ext}")
    ROOT.gSystem.Load("libRooFit"); ROOT.gSystem.ChangeDirectory(str(build))
    ROOT.gROOT.ProcessLine(f'.L {build / "dGoverdctPSigPdf.cxx"}+')
    out = {"expected_abs_physics": (0.906**2 - 0.423**2) / (0.906**2 + 0.423**2) / 0.754, "generator_level": {}, "reconstruction_level": {}}
    for name, g in gen.items():
        a = g["array"]
        out["generator_level"][name] = {"all": fit(a[:, 1], f"{name}_all", args.output_dir),
                                        "Lb": fit(a[a[:, 0] > 0, 1], f"{name}_Lb", args.output_dir),
                                        "antiLb": fit(a[a[:, 0] < 0, 1], f"{name}_antiLb", args.output_dir),
                                        "chunks": g["files"]}
    rec = json.loads(args.inputs.read_text())
    for scen, r in rec.items():
        cl = r["closure_helamp"]
        out["reconstruction_level"][scen] = {"alphaG": cl["alphaG"], "Lb": cl["alphaG_sign+1"], "antiLb": cl["alphaG_sign-1"],
                                             "n": cl["n_candidates"]}
    ref = out["generator_level"]["physics"]["all"]["alphaG"]
    for scen, r in out["reconstruction_level"].items():
        d = r["alphaG"][0] - ref[0]; e = np.hypot(r["alphaG"][1], ref[1])
        r["difference_to_generator"] = (d, e, d / e)
    (args.output_dir / "generator_level_closure.json").write_text(json.dumps(out, indent=1) + "\n")

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 4.6))
    labels, vals, errs, cols = [], [], [], []
    for k in ("all", "Lb", "antiLb"):
        g = out["generator_level"]["physics"][k]["alphaG"]
        labels.append(f"generator, {k}"); vals.append(g[0]); errs.append(g[1]); cols.append("black")
    for scen, r in out["reconstruction_level"].items():
        labels.append(f"reco, {scen}"); vals.append(r["alphaG"][0]); errs.append(r["alphaG"][1]); cols.append("#c0392b")
    y = np.arange(len(labels))[::-1]
    for v, yy, e, c in zip(vals, y, errs, cols):
        ax.errorbar([v], [yy], xerr=[e], fmt="o", color=c, ms=4, capsize=3)
    ax.axvspan(ref[0] - ref[1], ref[0] + ref[1], color="0.85", label="generator-level (all) ±1σ")
    ax.axvline(out["expected_abs_physics"], color="#4a6fa5", ls="--", label=f"0.642/0.754 = {out['expected_abs_physics']:.3f}")
    ax.set_yticks(y, labels, fontsize=8); ax.set_xlabel(r"fitted $\alpha_\gamma$ (PDF with $\alpha_\Lambda=0.754$)")
    ax.set_title("HELAMP: generator level (flat acceptance) vs reconstruction (PHSP acceptance)", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2); fig.tight_layout()
    fig.savefig(args.output_dir / "generator_vs_reco_closure.png", dpi=160); plt.close(fig)
    print(json.dumps({"generator": {k: v["all"]["alphaG"] for k, v in out["generator_level"].items()},
                      "generator_physics_by_charge": {k: out["generator_level"]["physics"][k]["alphaG"] for k in ("Lb", "antiLb")},
                      "reco_minus_gen_sigma": {k: round(v["difference_to_generator"][2], 2) for k, v in out["reconstruction_level"].items()}}, indent=1))


if __name__ == "__main__":
    main()
