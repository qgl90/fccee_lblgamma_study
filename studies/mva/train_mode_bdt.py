#!/usr/bin/env python3
"""Per-mode BDT (signal vs inclusive Z->bb) for Bs/B0 -> mu mu gamma, B -> K*0 gamma, B -> gamma gamma.

PI request 2026-12-05: train on a Zbb training slice, then apply a soft (storage) cut in the Stage 1
jobs of the remaining Zbb files. Same recipe as the Lb v5 BDT (XGBoost, event-hash split, no mass).

Usage (myenv; RBDT export needs ROOT 6.36, i.e. myenv/run):
  myenv/run python studies/mva/train_mode_bdt.py --mode mumu --out <dir> [--max-bkg 2000000]

Inputs (Stage 1 with mva_features: true):
  signal  config/studies/sig_v5_mva_<mode>.yaml outputs, truth-matched candidates (<p>_truth_matched == 1)
  bkg     config/studies/zbb_v5_mva_<mode>.yaml outputs, chunks 0..N-1 (training slice), candidates with
          <p>_truth_matched != 1 (truth is an evaluation label only, read after candidate building)
Split: per event, hash(sample, file basename, event_entry) -> train 50% / validation 25% / test 25%
(seed 20261205). Zbb chunks outside the slice are a further independent test sample.

Features: config/mode_bdt_features.json (mass and any set that rebuilds it are excluded: m^2 = E^2 - p^2,
and for gamma gamma E1, E2 and the opening angle). Missing values are -999 in Stage 1 and are kept as
values so XGBoost and TMVA RBDT agree.

Outputs in --out: model.json (XGBoost), model_rbdt.root (TMVA::Experimental RBDT, key `v5_weighted_bdt`, plus a `variables` TList),
training_summary.json (features, split, counts, AUCs, efficiencies vs cut, RBDT closure, mass-sculpting
check), scores_<split>.parquet (candidate keys, label, score, mass), SHA256SUMS.
"""
import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd
import uproot

REPO = Path(__file__).resolve().parents[2]
EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies"
XRD = "root://eoslhcb.cern.ch/"
SEED = 20261205
MODES = {
    "mumu": dict(prefix="bs", signal={"bs2mumugamma": "sig_v5_mva_mumu", "bd2mumugamma": "sig_v5_mva_mumu"},
                 bkg="zbb_v5_mva_mumu", mass="bs_mass", window=(4.5, 6.5)),
    "kst": dict(prefix="bk", signal={"bd2kstgamma": "sig_v5_mva_kst", "bs2kstgamma": "sig_v5_mva_kst"},
                bkg="zbb_v5_mva_kst", mass="bk_mass", window=(4.5, 6.5)),
    "gg": dict(prefix="gg", signal={"bs2gammagamma": "sig_v5_mva_gg", "bd2gammagamma": "sig_v5_mva_gg"},
               bkg="zbb_v5_mva_gg", mass="gg_mass", window=(4.0, 7.0)),
}


def eos_files(d):
    """List *.root in an EOS dir via the eos CLI (the FUSE view can be stale for job-written dirs)."""
    out = subprocess.run(["eos", "ls", d], capture_output=True, text=True,
                         env={**os.environ, "EOS_MGM_URL": "root://eoslhcb.cern.ch"})
    if out.returncode:
        return []
    return sorted(f"{d}/{x}" for x in out.stdout.split() if x.endswith(".root"))


def chunk_id(path):
    return int(Path(path).stem.split("_")[-1])


def split_code(samples, files, entries):
    """0 train, 1 validation, 2 test from a stable hash of (sample, file basename, event_entry)."""
    h = np.array([int(hashlib.sha1(f"{SEED}:{s}:{Path(f).name}:{e}".encode()).hexdigest()[:8], 16)
                  for s, f, e in zip(samples, files, entries)], dtype=np.uint64)
    u = h / float(0xFFFFFFFF)
    return np.where(u < 0.5, 0, np.where(u < 0.75, 1, 2))


def load(files, sample, features, prefix, mass, truth_sel):
    frames = []
    cols = features + [mass, f"{prefix}_truth_matched", "event_entry"]
    for f in files:
        t = uproot.open(XRD + f)["events"]
        if t.num_entries == 0:
            continue
        a = t.arrays(cols)
        n = ak.num(a[mass])
        flat = {c: ak.to_numpy(ak.flatten(a[c])) for c in features + [mass, f"{prefix}_truth_matched"]}
        flat["event_entry"] = np.repeat(ak.to_numpy(a.event_entry), ak.to_numpy(n))
        flat["candidate_slot"] = ak.to_numpy(ak.flatten(ak.local_index(a[mass])))
        df = pd.DataFrame(flat)
        df["file"] = Path(f).name
        df["chunk"] = chunk_id(f)
        df["sample"] = sample
        tm = df[f"{prefix}_truth_matched"] == 1
        frames.append(df[tm] if truth_sel == "matched" else df[~tm])
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=cols)


def auc(y, s):
    order = np.argsort(s)
    r = np.empty(len(s)); r[order] = np.arange(1, len(s) + 1)
    npos = y.sum(); nneg = len(y) - npos
    return float((r[y == 1].sum() - npos * (npos + 1) / 2) / (npos * nneg)) if npos and nneg else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=MODES)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-bkg-chunk", type=int, default=439, help="last Zbb chunk of the training slice")
    ap.add_argument("--max-bkg", type=int, default=2_000_000, help="cap on Zbb training candidates (random)")
    ap.add_argument("--trees", type=int, default=800)
    ap.add_argument("--depth", type=int, default=4)
    ap.add_argument("--lr", type=float, default=0.05)
    ap.add_argument("--no-rbdt", action="store_true")
    ap.add_argument("--signal-study", help="override the signal study name (e.g. mva_pilot_<mode> for a smoke test)")
    ap.add_argument("--bkg-study", help="override the Zbb study name")
    a = ap.parse_args()
    import xgboost as xgb

    m = dict(MODES[a.mode]); p = m["prefix"]
    if a.signal_study:
        m["signal"] = {k: a.signal_study for k in m["signal"]}
    if a.bkg_study:
        m["bkg"] = a.bkg_study
    feats = json.loads((REPO / "config/mode_bdt_features.json").read_text())["modes"][a.mode]["features"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    sig = []
    for sample, study in m["signal"].items():
        files = eos_files(f"{EOS}/{study}/stage1/{sample}")
        if files:
            sig.append(load(files, sample, feats, p, m["mass"], "matched"))
        print(f"signal {sample}: {len(files)} files, {len(sig[-1]) if files else 0} truth-matched candidates")
    sig = pd.concat(sig, ignore_index=True)
    bfiles = [f for f in eos_files(f"{EOS}/{m['bkg']}/stage1/zbb") if chunk_id(f) <= a.max_bkg_chunk]
    bkg = load(bfiles, "zbb", feats, p, m["mass"], "unmatched")
    print(f"zbb: {len(bfiles)} files (chunks <= {a.max_bkg_chunk}), {len(bkg)} candidates")

    for df, y in ((sig, 1), (bkg, 0)):
        df["label"] = y
        df["split"] = split_code(df["sample"], df["file"], df["event_entry"])
    data = pd.concat([sig, bkg], ignore_index=True)
    X = data[feats].to_numpy(np.float32)
    X[~np.isfinite(X)] = -999.0
    data[feats] = X
    tr = data[data.split == 0]
    if (tr.label == 0).sum() > a.max_bkg:
        keep = tr[tr.label == 0].sample(a.max_bkg, random_state=SEED).index
        tr = pd.concat([tr[tr.label == 1], tr.loc[keep]])
    w = np.where(tr.label == 1, 1.0, (tr.label == 1).sum() / max(1, (tr.label == 0).sum()))
    va = data[data.split == 1]
    clf = xgb.XGBClassifier(n_estimators=a.trees, max_depth=a.depth, learning_rate=a.lr, subsample=0.8,
                            colsample_bytree=0.8, tree_method="hist", objective="binary:logistic",
                            eval_metric="auc", random_state=SEED, n_jobs=8)
    clf.fit(tr[feats].to_numpy(np.float32), tr.label.to_numpy(), sample_weight=w,
            eval_set=[(va[feats].to_numpy(np.float32), va.label.to_numpy())], verbose=False)
    clf.save_model(out / "model.json")
    data["score"] = clf.predict_proba(data[feats].to_numpy(np.float32))[:, 1]

    summ = {"mode": a.mode, "prefix": p, "features": feats, "seed": SEED,
            "split_rule": "sha1(seed:sample:file basename:event_entry) -> <0.5 train, <0.75 validation, else test",
            "xgboost": {"n_estimators": a.trees, "max_depth": a.depth, "learning_rate": a.lr, "subsample": 0.8,
                        "colsample_bytree": 0.8, "version": xgb.__version__},
            "inputs": {"signal": {s: f"{EOS}/{st}/stage1/{s}" for s, st in m["signal"].items()},
                       "zbb": f"{EOS}/{m['bkg']}/stage1/zbb", "zbb_chunks": [0, a.max_bkg_chunk],
                       "zbb_files": len(bfiles)},
            "counts": {}, "auc": {}, "efficiency_vs_cut": {}}
    for code, name in ((0, "train"), (1, "validation"), (2, "test")):
        d = data[data.split == code]
        summ["counts"][name] = {"signal": int((d.label == 1).sum()), "zbb": int((d.label == 0).sum())}
        summ["auc"][name] = auc(d.label.to_numpy(), d.score.to_numpy())
        d[["sample", "file", "chunk", "event_entry", "candidate_slot", "label", "score", m["mass"]]] \
            .to_parquet(out / f"scores_{name}.parquet")
    te = data[data.split == 2]
    for cut in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9, 0.95, 0.99):
        s = te[te.label == 1]; b = te[te.label == 0]
        summ["efficiency_vs_cut"][str(cut)] = {"signal_candidates": float((s.score > cut).mean()),
                                               "zbb_candidates": float((b.score > cut).mean()),
                                               "zbb_candidates_pass": int((b.score > cut).sum())}
    # mass sculpting: Zbb test mass shape before / after a loose and a tight cut (window, 20 bins)
    lo, hi = m["window"]; edges = np.linspace(lo, hi, 21)
    b = te[te.label == 0]
    h0 = np.histogram(b[m["mass"]], edges)[0]
    summ["mass_sculpting"] = {"edges": edges.tolist(), "all": h0.tolist()}
    for cut in (0.4, 0.9):
        h = np.histogram(b[m["mass"]][b.score > cut], edges)[0]
        summ["mass_sculpting"][f"score>{cut}"] = h.tolist()
    imp = clf.get_booster().get_score(importance_type="gain")
    summ["gain"] = {feats[int(k[1:])] if k.startswith("f") and k[1:].isdigit() else k: v for k, v in
                    sorted(imp.items(), key=lambda x: -x[1])}

    if not a.no_rbdt:
        import sys
        import ROOT
        sys.path.insert(0, str(REPO / "studies/reconstruction"))
        from train_v5_weighted_bdt import export_tmva_rbdt  # handles the XGBoost >= 3 base_score format
        rpath = Path(export_tmva_rbdt(clf, feats, out))
        rpath.rename(out / "model_rbdt.root")
        rb = ROOT.TMVA.Experimental.RBDT("v5_weighted_bdt", str(out / "model_rbdt.root"))
        sub = data.sample(min(5000, len(data)), random_state=SEED)
        xs = sub[feats].to_numpy(np.float32)
        rs = np.array([rb.Compute(list(map(float, r)))[0] for r in xs])
        summ["rbdt_closure_max_abs_diff"] = float(np.max(np.abs(rs - sub.score.to_numpy())))
    (out / "training_summary.json").write_text(json.dumps(summ, indent=1) + "\n")
    with open(out / "SHA256SUMS", "w") as fh:
        for f in sorted(out.glob("model*")):
            fh.write(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n")
    print(json.dumps({k: summ[k] for k in ("counts", "auc")}, indent=1))
    print("efficiency (test):", json.dumps(summ["efficiency_vs_cut"]))
    print("rbdt closure:", summ.get("rbdt_closure_max_abs_diff"))


if __name__ == "__main__":
    main()
