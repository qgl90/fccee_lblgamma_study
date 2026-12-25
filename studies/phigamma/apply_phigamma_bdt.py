#!/usr/bin/env python3
"""Apply the frozen phi gamma BDTs (version folder on EOS) to Stage 1 files and keep the candidates that pass a loose cut.

Fold rule of the training: model_fold<k> scores events with input_entry % 2 == k, so no training event is scored by its own model.
Truth is only read for the passing candidates (labels of the two tracks and the photon).

  python studies/phigamma/apply_phigamma_bdt.py --files LIST --out OUT.npz [--keep 0.98] [--part k/n]
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

MODELS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/bdt_models/bs2phigamma_vs_zbb/v1_20261224_recov7_refIDEA"
SETS = {"noDL": "without_decay_length", "noDLshape": "without_decay_length_plus_shape", "DL": "with_decay_length"}
_cache = {}


def models(folder):
    if not _cache:
        import xgboost as xgb
        for s, d in SETS.items():
            meta = json.loads(Path(folder, d, "features_and_cuts.json").read_text())
            b = []
            for k in (0, 1):
                m = xgb.Booster({"nthread": 1})
                m.load_model(str(Path(folder, d, f"model_fold{k}.json")))
                b.append(m)
            _cache[s] = (meta["features_in_order"], meta["cuts"], b)
    return _cache


def one(args):
    import xgboost as xgb
    path, folder, keep = args
    ms = models(folder)
    feats = sorted({f for v in ms.values() for f in v[0]})
    other = ["bp_mass", "bp_phi_mass", "bp_truth_matched", "bp_pid_ok", "bp_t_true", "bp_ft_B_other"]
    legs = ["bp_kplus_index", "bp_kminus_index", "bp_photon_index"]
    with uproot.open(path) as r:
        a = r["events"].arrays(feats + other + legs + ["reco_mc_pdg", "reco_mc_parent_pdg", "reco_mc_parent_index", "input_entry", "input_file_hash"])
        nproc = int(r["eventsProcessed"].member("fVal")) if hasattr(r["eventsProcessed"], "member") else int(r["eventsProcessed"])
    n = ak.to_numpy(ak.num(a["bp_mass"]))
    flat = {f: ak.to_numpy(ak.flatten(a[f])) for f in feats + other}
    entry = np.repeat(ak.to_numpy(a["input_entry"]).astype(np.int64), n)
    event = np.repeat(ak.to_numpy(a["input_file_hash"]).astype(np.int64), n) * 1_000_000 + entry
    true_event = np.repeat(ak.to_numpy(ak.any(a["bp_truth_matched"] == 1, axis=1)), n)
    fold = entry % 2
    out, ok = {}, np.zeros(len(entry), bool)
    for s, (names, cuts, b) in ms.items():
        x = np.column_stack([flat[f] for f in names]).astype(np.float32)
        x[~np.isfinite(x)] = -999.
        score = np.zeros(len(x), np.float32)
        for k in (0, 1):
            if (fold == k).any():
                score[fold == k] = b[k].predict(xgb.DMatrix(x[fold == k]), output_margin=True)
        out["score_" + s] = score
        ok |= score > (np.take(cuts[str(keep)], fold) if keep else -np.inf)
    out.update(event=event, fold=fold.astype(np.int8), true_event=true_event, **{o[3:]: flat[o] for o in other})
    for c in ("pdg", "parent_pdg", "parent_index"):
        v = [ak.to_numpy(ak.flatten(a["reco_mc_" + c][a[g]])) for g in legs]
        out["leg_" + c] = np.stack(v, axis=1).astype(np.int32)
    return {k: v[ok] for k, v in out.items()}, nproc, len(n)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", type=Path, required=True, help="text file, one path per line")
    ap.add_argument("--models", default=MODELS)
    ap.add_argument("--keep", type=float, default=0.98, help="keep candidates above this signal-efficiency cut of any BDT (0: all)")
    ap.add_argument("--part", default="0/1")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    k, n = map(int, a.part.split("/"))
    files = a.files.read_text().split()[k::n]
    with ProcessPoolExecutor(a.jobs) as ex:
        r = list(ex.map(one, [(f, a.models, a.keep) for f in files], chunksize=5))
    np.savez_compressed(a.out, files=len(files), processed=sum(x[1] for x in r), kept_events=sum(x[2] for x in r),
                        **{c: np.concatenate([x[0][c] for x in r]) for c in r[0][0]})
    print(a.out, "files", len(files), "events", sum(x[1] for x in r), "stage-1 events", sum(x[2] for x in r), "candidates kept", sum(len(x[0]["event"]) for x in r))


if __name__ == "__main__":
    main()
