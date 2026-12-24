#!/usr/bin/env python3
"""Validate the 1k MVA-enabled gamma gamma pilot against the frozen BDT.

Stage 1 stores the 25 model inputs, not a score.  This module scores every
pilot candidate with the frozen model and, for the Bs signal chunk that reuses
the frozen Stage-0 input, compares the score with the stored frozen score on
the exact same candidates.  Feed-down samples have no frozen score target;
their score distributions and threshold yields are recorded, not called a
closure.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
PILOT = REPO / "outputs/studies/b2gammagamma_v5_mva_pilot/stage1"
MODEL = Path("/tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg")
CACHE = Path("/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet")
KEYS = Path("/tmp/rquaglia@cern.ch/gg_sm_reach/v3_candidate_keys.parquet")
DEFAULT_OUT = REPO / "docs/data/gg_mva_pilot_validation_20261212.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_mva_pilot_validation_20261212.png"
SAMPLES = {
    "bd2gammagamma": "B0 signal",
    "bs2gammagamma": "Bs signal",
    "bd2pi0pi0": "B0 -> pi0 pi0",
    "bs2pi0pi0": "Bs -> pi0 pi0",
    "bd2pi0eta": "B0 -> pi0 eta",
    "bs2pi0eta": "Bs -> pi0 eta",
    "bd2etaeta": "B0 -> eta eta",
    "bs2etaeta": "Bs -> eta eta",
}
CUTS = [0.4, 0.9, 0.99, 0.999, 0.9999]


def load_model():
    import xgboost as xgb
    summary = json.loads((MODEL / "training_summary.json").read_text())
    features = summary["features"]
    bst = xgb.Booster()
    bst.load_model(str(MODEL / "model.json"))
    return features, bst


def read_scored(sample, features, bst):
    import awkward as ak
    import uproot
    import xgboost as xgb

    p = PILOT / sample / "chunk_0.root"
    with uproot.open(p) as f:
        t = f["events"]
        keys = set(t.keys())
        missing = [x for x in features if x not in keys]
        if missing:
            raise KeyError(f"{sample}: missing features {missing}")
        cols = ["event_entry", "input_entry", "gg_mass", "gg_truth_matched"] + features
        cols = [c for c in cols if c in keys]
        a = t.arrays(cols)
        n = ak.to_numpy(ak.num(a.gg_mass)).astype(np.int64)
        n_events = int(t.num_entries)
    mass = ak.to_numpy(ak.flatten(a.gg_mass)).astype(float)
    slot = np.concatenate([np.arange(x, dtype=np.int64) for x in n]) if len(n) else np.array([], dtype=np.int64)
    X = np.column_stack([ak.to_numpy(ak.flatten(a[c])).astype(np.float32) for c in features])
    nonfinite = int((~np.isfinite(X)).sum())
    X[~np.isfinite(X)] = -999.0
    score = bst.predict(xgb.DMatrix(X))
    out = pd.DataFrame({
        "file": "chunk_0.root",
        "event_entry": np.repeat(ak.to_numpy(a.event_entry), n) if "event_entry" in a.fields else np.repeat(np.arange(n_events), n),
        "input_entry": np.repeat(ak.to_numpy(a.input_entry), n) if "input_entry" in a.fields else np.repeat(np.arange(n_events), n),
        "slot": slot,
        "mass": mass,
        "score_new": score,
        "sample": sample,
    })
    if "gg_truth_matched" in a.fields:
        out["truth_matched"] = ak.to_numpy(ak.flatten(a.gg_truth_matched)).astype(np.int64)
    return out, {"file": str(p), "events": n_events, "candidates": int(len(out)),
                 "nonfinite_features": nonfinite, "missing_features": missing,
                 "has_input_entry": "input_entry" in keys, "has_event_entry": "event_entry" in keys}


def _frozen_bs_closure(pilot_bs):
    keys = pd.read_parquet(KEYS)
    keys = keys[(keys["sample"] == "bs2gammagamma") & (keys["file"] == "chunk_0.root")].copy()
    keys["m"] = keys["gg_mass"].astype(float).round(3)
    cache = pd.read_parquet(CACHE, columns=["score", "event", "mass_nominal", "kind", "sample", "file"])
    cache = cache[(cache.kind == "signal") & (cache["sample"] == "bs2gammagamma") & (cache.file == "chunk_0.root")].copy()
    cache["m"] = cache["mass_nominal"].astype(float).round(3)
    p = pilot_bs.copy()
    p["m"] = p["mass"].astype(float).round(3)
    joined = p.merge(keys[["file", "input_entry", "candidate_slot", "m", "event", "sample"]],
                     left_on=["file", "input_entry", "slot", "m"],
                     right_on=["file", "input_entry", "candidate_slot", "m"],
                     how="inner", suffixes=("", "_key"))
    matched = joined.merge(cache[["sample", "file", "event", "m", "score"]],
                           on=["sample", "file", "event", "m"], how="inner")
    d = matched["score_new"].to_numpy() - matched["score"].to_numpy()
    return {
        "pilot_candidates": int(len(pilot_bs)),
        "frozen_key_candidates": int(len(keys)),
        "matched_to_keys": int(len(joined)),
        "matched_to_frozen_score": int(len(matched)),
        "missing_from_frozen_cache": int(len(joined) - len(matched)),
        "max_abs_score_difference": float(np.max(np.abs(d))) if len(d) else None,
        "mean_abs_score_difference": float(np.mean(np.abs(d))) if len(d) else None,
        "cut_discordances": {str(c): int(((matched.score_new >= c) != (matched.score >= c)).sum()) for c in CUTS},
    }, matched


def plot(all_df, matched, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    if len(matched):
        ax[0].plot(matched["score"], matched["score_new"], ".", ms=3, alpha=0.4)
        ax[0].plot([0, 1], [0, 1], "--", color="grey", lw=0.8)
        ax[0].set_xlabel("frozen stored score")
        ax[0].set_ylabel("pilot recomputed score")
        ax[0].set_title("Bs signal: exact candidate closure")
    ax[0].set_xlim(0, 1); ax[0].set_ylim(0, 1); ax[0].grid(alpha=0.25)
    for sample, label in SAMPLES.items():
        s = all_df[all_df["sample"] == sample]["score_new"].to_numpy()
        if len(s):
            ax[1].hist(s, bins=np.linspace(0, 1, 51), histtype="step", lw=1, label=label)
    ax[1].set_yscale("log")
    ax[1].set_xlabel("frozen-model score on pilot candidates")
    ax[1].set_ylabel("candidates")
    ax[1].set_title("1k pilot score distributions")
    ax[1].legend(fontsize=6, ncol=2, frameon=False)
    ax[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--fig", type=Path, default=DEFAULT_FIG)
    args = ap.parse_args()
    features, bst = load_model()
    frames, audits = [], {}
    for sample in SAMPLES:
        df, audit = read_scored(sample, features, bst)
        frames.append(df)
        audits[sample] = audit
    all_df = pd.concat(frames, ignore_index=True)
    closure, matched = _frozen_bs_closure(all_df[all_df["sample"] == "bs2gammagamma"])
    out = {
        "schema_version": 1,
        "name": "gg_mva_pilot_validation_20261212",
        "status": "pilot_score_and_feature_closure_not_a_final_selection",
        "study": "b2gammagamma_v5_mva_pilot",
        "model": str(MODEL),
        "features": features,
        "cuts": CUTS,
        "samples": {},
        "bs_signal_closure": closure,
        "limitations": [
            "1k events per forced mode; the Bs signal reuses the frozen external Stage-0 chunk 0.",
            "Only the Bs signal has an exact frozen-score target; B0 and feed-down distributions are not a closure.",
            "No pi0/eta veto, fit, or physical normalisation is applied here.",
            "The frozen model was trained on Zbb and signal candidates; feed-down scores are extrapolations.",
        ],
    }
    for sample, label in SAMPLES.items():
        df = all_df[all_df["sample"] == sample]
        s = df["score_new"].to_numpy()
        out["samples"][sample] = {
            "label": label,
            "audit": audits[sample],
            "candidates": int(len(df)),
            "score": {
                "median": float(np.median(s)) if len(s) else None,
                "q90": float(np.quantile(s, 0.9)) if len(s) else None,
                "q99": float(np.quantile(s, 0.99)) if len(s) else None,
                "max": float(np.max(s)) if len(s) else None,
                "counts_above": {str(c): int((s >= c).sum()) for c in CUTS},
            },
            "truth_matched": int(df["truth_matched"].sum()) if "truth_matched" in df else None,
        }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1) + "\n")
    if args.fig:
        args.fig.parent.mkdir(parents=True, exist_ok=True)
        plot(all_df, matched, args.fig)
    print(f"wrote {args.out} and {args.fig}")
    print("Bs closure", closure)
    for s, v in out["samples"].items():
        print(s, v["candidates"], v["score"]["counts_above"])


if __name__ == "__main__":
    main()
