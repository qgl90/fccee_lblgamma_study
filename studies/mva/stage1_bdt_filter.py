#!/usr/bin/env python3
"""Soft BDT (storage) cut on one B-mode Stage 1 file: score every candidate, keep events with a candidate
above the cut, keep every branch. PI request 2026-12-05: process the full Zbb sample with the per-mode
BDTs of studies/mva/train_mode_bdt.py applied in the Stage 1 job.

  myenv/run python studies/mva/stage1_bdt_filter.py --input stage1_v5.root --model-dir <dir> --cut 0.05 \
      --output stage1_bdt.root

Added per-event branches: <p>_bdt_score (RVec<double>, aligned with <p>_mass), <p>_bdt_pass (score > cut),
stage1_entry (row in the unfiltered Stage 1 file). The Stage 1 counters eventsProcessed/eventsSelected are
copied, and the counts before/after the cut are written as TParameter<Long64_t> bdt_<name> (hadd-summable)
and in the <output>.bdt.json sidecar. The score uses model.json (XGBoost) and features from
training_summary.json; candidates with a non-finite input get -999 for it, as in training.
"""
import argparse
import hashlib
import json
from pathlib import Path

import ROOT  # before xgboost: importing xgboost first breaks cling's JIT symbol materialisation

import awkward as ak
import numpy as np
import uproot

LOOKUP = r"""
namespace bdt_filter {
using ROOT::VecOps::RVec;
std::vector<double> flat; std::vector<long long> offs;
void set(const RVec<double>& f, const RVec<long long>& o) { flat.assign(f.begin(), f.end()); offs.assign(o.begin(), o.end()); }
RVec<double> scoreAt(unsigned long long e) { return RVec<double>(flat.begin() + offs.at(e), flat.begin() + offs.at(e + 1)); }
RVec<int> pass(const RVec<double>& s, double c) { RVec<int> r(s.size()); for (size_t i = 0; i < s.size(); ++i) r[i] = s[i] > c; return r; }
bool any(const RVec<int>& p) { for (auto x : p) if (x) return true; return false; }
}
"""


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--model-dir", required=True, type=Path)
    ap.add_argument("--cut", type=float, required=True)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--tree", default="events")
    a = ap.parse_args()
    ROOT.gROOT.SetBatch(True)
    ROOT.DisableImplicitMT()
    ROOT.gSystem.Load("libROOTVecOps")
    if not ROOT.gInterpreter.Declare(LOOKUP):
        raise RuntimeError("could not compile the lookup helpers")
    import xgboost as xgb

    summ = json.loads((a.model_dir / "training_summary.json").read_text())
    feats, p = summ["features"], summ["prefix"]
    mass = f"{p}_mass"
    booster = xgb.Booster(); booster.load_model(str(a.model_dir / "model.json"))

    with uproot.open(a.input) as f:
        t = f[a.tree]
        stage1 = {k: int(f[k].member("fVal")) for k in ("eventsProcessed", "eventsSelected") if k in f}
        n_ev = t.num_entries
        arr = t.arrays(feats + [mass] + ([f"{p}_truth_matched"] if f"{p}_truth_matched" in t.keys() else []))
    ncand = ak.to_numpy(ak.num(arr[mass])).astype(np.int64)
    X = np.column_stack([ak.to_numpy(ak.flatten(arr[c])).astype(np.float32) for c in feats]) if ncand.sum() \
        else np.zeros((0, len(feats)), np.float32)
    X[~np.isfinite(X)] = -999.0
    score = booster.predict(xgb.DMatrix(X)).astype(np.float64) if len(X) else np.zeros(0)
    offs = np.concatenate([[0], np.cumsum(ncand)]).astype(np.int64)
    passc = score > a.cut
    ev_pass = np.add.reduceat(passc, offs[:-1]) > 0 if len(score) else np.zeros(n_ev, bool)
    ev_pass &= ncand > 0
    counts = {"events_in": int(n_ev), "events_out": int(ev_pass.sum()), "candidates_in": int(len(score)),
              "candidates_pass": int(passc.sum())}
    if f"{p}_truth_matched" in arr.fields:
        tm = ak.to_numpy(ak.flatten(arr[f"{p}_truth_matched"])) == 1
        counts.update({"truth_candidates_in": int(tm.sum()), "truth_candidates_pass": int((tm & passc).sum())})

    ROOT.bdt_filter.set(ROOT.VecOps.AsRVec(score), ROOT.VecOps.AsRVec(offs.astype(np.int64)))
    df = ROOT.RDataFrame(a.tree, a.input)
    columns = [str(c) for c in df.GetColumnNames()]
    for c in columns:
        ty = str(df.GetColumnType(c))
        if ty.startswith("ROOT::VecOps::RVec<vector<"):
            ROOT.gInterpreter.GenerateDictionary(ty.replace("vector<", "std::vector<"), "vector;ROOT/RVec.hxx")
    df = (df.Define("stage1_entry", "static_cast<unsigned long long>(rdfentry_)")
            .Define(f"{p}_bdt_score", "bdt_filter::scoreAt(rdfentry_)")
            .Define(f"{p}_bdt_pass", f"bdt_filter::pass({p}_bdt_score, {a.cut!r})")
            .Filter(f"bdt_filter::any({p}_bdt_pass)", "candidate above the soft BDT cut"))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    opts = ROOT.RDF.RSnapshotOptions(); opts.fMode = "RECREATE"
    df.Snapshot(a.tree, str(a.output), columns + ["stage1_entry", f"{p}_bdt_score", f"{p}_bdt_pass"], opts)

    with uproot.open(a.output) as o:
        written = o[a.tree].arrays(["stage1_entry", f"{p}_bdt_pass", f"{p}_bdt_score", mass]) if counts["events_out"] else None
    if counts["events_out"]:
        if len(written) != counts["events_out"]:
            raise RuntimeError("written events differ from the expected count")
        if not ak.all(ak.num(written[f"{p}_bdt_score"]) == ak.num(written[mass])):
            raise RuntimeError("scores not aligned with candidates")
        if int(ak.sum(written[f"{p}_bdt_pass"])) != counts["candidates_pass"]:
            raise RuntimeError("passing candidates differ from the count")
        s_ref = score[np.concatenate([np.arange(offs[i], offs[i + 1]) for i in np.flatnonzero(ev_pass)])]
        if not np.allclose(ak.to_numpy(ak.flatten(written[f"{p}_bdt_score"])), s_ref):
            raise RuntimeError("scores in the output differ from the computed scores")
    rf = ROOT.TFile.Open(str(a.output), "UPDATE")
    for k, v in stage1.items():
        rf.WriteObject(ROOT.TParameter["Long64_t"](k, v), k)
    for k, v in counts.items():
        rf.WriteObject(ROOT.TParameter["Long64_t"](f"bdt_{k}", v), f"bdt_{k}")
    rf.Close()
    meta = {"stage": "Stage 1 soft BDT cut (studies/mva/stage1_bdt_filter.py)", "input": a.input,
            "output": str(a.output), "cut": a.cut, "operator": ">", "prefix": p, "features": feats,
            "model_dir": str(a.model_dir), "model_sha256": sha256(a.model_dir / "model.json"),
            "stage1_counters": stage1, "counts": counts, "root_version": str(ROOT.gROOT.GetVersion()),
            "semantics": "Kept events retain all candidates; select with <p>_bdt_pass. Truth counts are labels only."}
    Path(str(a.output) + ".bdt.json").write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps({"counts": counts, "stage1": stage1}))


if __name__ == "__main__":
    main()
