#!/usr/bin/env python3
"""Bounded review of B(s) -> gamma gamma background discriminants.

Reads a bounded, event-hash-split subset of the already-produced Stage-1
gamma gamma candidates (nominal reference IDEA response) and compares:

  * the frozen 25-input BDT feature set;
  * one-group-at-a-time removal at fixed 70% signal efficiency;
  * single-feature cuts at fixed 70% signal efficiency;
  * the stored-but-not-trained energy asymmetry and thrust projections.

This is a diagnostic review, not a replacement for the frozen BDT or a new
production.  The candidate mass is read only for bookkeeping and is never a
model input.  The truth label is attached after candidate building.
"""
import argparse
import hashlib
import json
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd
import uproot

REPO = Path(__file__).resolve().parents[2]
EOS = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies")
SIG_STUDIES = {
    "bs2gammagamma": EOS / "sig_v5_mva_gg/stage1/bs2gammagamma",
    "bd2gammagamma": EOS / "sig_v5_mva_gg/stage1/bd2gammagamma",
}
BKG_DIR = EOS / "zbb_v5_mva_gg/stage1/zbb"
DEFAULT_OUT = REPO / "docs/data/gg_discriminant_review_20261217.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_discriminant_groups_20261217.png"
SEED = 20261217

GROUPS = {
    "energy_kinematics": ["gg_photon1_energy", "gg_photon2_energy",
                          "gg_mva_b_eta", "gg_mva_gamma1_eta", "gg_mva_gamma2_eta"],
    "z_closure": ["gg_mva_delta_e", "gg_mva_delta_p",
                  "gg_mva_n_same_hemi", "gg_mva_n_opp_hemi"],
    "isolation": ["gg_mva_iso_g1_all_e", "gg_mva_iso_g1_all_n",
                  "gg_mva_iso_g2_all_e", "gg_mva_iso_g2_all_n"],
    "flavour_tagging": ["gg_ft_B_associated", "gg_ft_B_other",
                        "gg_ft_C_associated", "gg_ft_C_other",
                        "gg_ft_S_associated", "gg_ft_S_other",
                        "gg_ft_Q_associated", "gg_ft_Q_other",
                        "gg_ft_G_associated", "gg_ft_G_other"],
    "event_shape_thrust": ["gg_photon1_thrust_cos", "gg_photon2_thrust_cos"],
}
EXTRA = ["gg_energy_asymmetry"]


def split_code(sample, file, event_entry):
    key = f"{SEED}:{sample}:{file}:{int(event_entry)}".encode()
    return int.from_bytes(hashlib.sha1(key).digest()[:8], "big") / 2**64


def load_files(files, sample, features, truth_mode):
    frames = []
    for path in files:
        path = Path(path)
        with uproot.open(path) as f:
            t = f["events"]
            keys = set(t.keys())
            cols = ["event_entry", "gg_mass", "gg_truth_matched"] + features
            missing = [c for c in cols if c not in keys]
            if missing:
                raise KeyError(f"{path}: missing {missing}")
            a = t.arrays(cols)
            n = ak.to_numpy(ak.num(a["gg_mass"], axis=-1)).astype(np.int64)
            if len(n) == 0:
                continue
            flat = {c: ak.to_numpy(ak.flatten(a[c])).astype(np.float64) for c in cols if c not in ("event_entry",)}
            ev = np.repeat(ak.to_numpy(a.event_entry).astype(np.int64), n)
            matched = flat["gg_truth_matched"] == 1
            keep = matched if truth_mode == "matched" else (~matched if truth_mode == "unmatched" else np.ones(len(ev), bool))
            d = pd.DataFrame({"event_entry": ev[keep], "gg_mass": flat["gg_mass"][keep]})
            for c in features:
                d[c] = flat[c][keep]
            d["sample"] = sample
            d["file"] = path.name
            d["split"] = [split_code(sample, path.name, e) for e in d["event_entry"]]
            frames.append(d)
    if not frames:
        raise RuntimeError(f"no candidates read for {sample}")
    return pd.concat(frames, ignore_index=True)


def xgb_model(features, seed=SEED):
    import xgboost as xgb
    return xgb.XGBClassifier(
        n_estimators=180, max_depth=3, learning_rate=0.08,
        subsample=0.8, colsample_bytree=0.8, eval_metric="logloss",
        n_jobs=4, random_state=seed,
    )


def evaluate(model, test, features, label):
    from sklearn.metrics import roc_auc_score
    X = np.array(test[features].to_numpy(np.float32), copy=True)
    X[~np.isfinite(X)] = -999.0
    score = model.predict_proba(X)[:, 1]
    y = test["label"].to_numpy()
    sig = score[y == 1]
    bkg = score[y == 0]
    thr = float(np.quantile(sig, 0.30)) if len(sig) else 1.0
    bkg_eff = float(np.mean(bkg >= thr)) if len(bkg) else None
    sig_eff = float(np.mean(sig >= thr)) if len(sig) else None
    return {
        "label": label,
        "features": features,
        "test_signal": int(len(sig)),
        "test_background": int(len(bkg)),
        "auc": float(roc_auc_score(y, score)) if len(np.unique(y)) > 1 else None,
        "signal_efficiency_at_70pct_cut": sig_eff,
        "background_efficiency_at_70pct_signal": bkg_eff,
        "rejection_at_70pct_signal": (1.0 / bkg_eff) if bkg_eff and bkg_eff > 0 else None,
        "threshold": thr,
        "score_signal_q30": thr,
        "score_signal_median": float(np.median(sig)) if len(sig) else None,
        "score_background_median": float(np.median(bkg)) if len(bkg) else None,
    }


def simple_cut(test, feature, train=None):
    """One-feature threshold giving ~70% signal efficiency on test."""
    tr = test if train is None else train
    s = tr[feature].to_numpy(float)
    s = s[np.isfinite(s)]
    if len(s) < 10:
        return None
    # Quantiles are taken on signal only; background efficiency is evaluated on test.
    y = test["label"].to_numpy()
    sig = test[feature].to_numpy(float)[y == 1]
    sig = sig[np.isfinite(sig)]
    bkg = test[feature].to_numpy(float)[y == 0]
    bkg = bkg[np.isfinite(bkg)]
    if len(sig) < 10:
        return None
    s = tr[feature].to_numpy(float)[tr["label"].to_numpy() == 1]
    s = s[np.isfinite(s)]
    if len(s) < 10:
        return None
    best = None
    for direction, q in (("greater", 0.30), ("less", 0.70)):
        threshold = float(np.quantile(s, q))
        if direction == "greater":
            se = float(np.mean(sig >= threshold))
            be = float(np.mean(bkg >= threshold))
        else:
            se = float(np.mean(sig <= threshold))
            be = float(np.mean(bkg <= threshold))
        if se < 0.65 or se > 0.75:
            continue
        cand = {"feature": feature, "direction": direction, "threshold": threshold,
                "signal_efficiency": se, "background_efficiency": be,
                "rejection": (1.0 / be) if be > 0 else None}
        if best is None or (cand["background_efficiency"] or 1) < (best["background_efficiency"] or 1):
            best = cand
    return best


def plot(out, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    groups = out["group_ablation"]
    labels = [g["label"] for g in groups]
    vals = [100 * g["background_efficiency_at_70pct_signal"] for g in groups]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    axes[0].bar(range(len(labels)), vals, color=["#1f4e79"] + ["#7fa7c9"] * (len(labels) - 1))
    axes[0].set_xticks(range(len(labels)), labels, rotation=25, ha="right", fontsize=8)
    axes[0].set_ylabel("Z->bb candidates kept at 70% signal [%]")
    axes[0].set_title("BDT group removal (lower is better)")
    axes[0].grid(axis="y", alpha=0.25)

    cuts = out["simple_cuts_at_70pct_signal"]
    top = sorted([c for c in cuts if c["background_efficiency"] is not None],
                 key=lambda c: c["background_efficiency"])[:10]
    axes[1].bar(range(len(top)), [100 * c["background_efficiency"] for c in top],
                color=["#b26a00"] * len(top))
    axes[1].set_xticks(range(len(top)), [c["feature"].replace("gg_", "") for c in top],
                       rotation=35, ha="right", fontsize=7)
    axes[1].set_ylabel("Z->bb candidates kept at 70% signal [%]")
    axes[1].set_title("Best single-feature cut at 70% signal")
    axes[1].grid(axis="y", alpha=0.25)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-signal-files", type=int, default=4, help="files per signal sample")
    ap.add_argument("--max-bkg-files", type=int, default=40, help="Zbb files to read")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--fig", type=Path, default=DEFAULT_FIG)
    a = ap.parse_args()

    summary = json.loads((REPO / "docs/data/mode_bdt_gg_20261205.json").read_text())
    features = list(summary["features"])
    extra = [x for x in EXTRA if x not in features]
    all_cols = features + extra

    frames = []
    inputs = {}
    for sample, root in SIG_STUDIES.items():
        files = sorted(root.glob("chunk_*.root"), key=lambda p: int(p.stem.split("_")[1]))[:a.max_signal_files]
        inputs[sample] = [str(p) for p in files]
        frames.append(load_files(files, sample, all_cols, "matched"))
    bfiles = sorted(BKG_DIR.glob("chunk_*.root"), key=lambda p: int(p.stem.split("_")[1]))[:a.max_bkg_files]
    inputs["zbb"] = [str(p) for p in bfiles]
    frames.append(load_files(bfiles, "zbb", all_cols, "unmatched"))
    data = pd.concat(frames, ignore_index=True)
    data["label"] = data["sample"].isin(SIG_STUDIES).astype(int)
    train = data[data["split"] < 0.5].copy()
    test = data[data["split"] >= 0.5].copy()

    def fit_eval(cols):
        Xtr = np.array(train[cols].to_numpy(np.float32), copy=True); Xtr[~np.isfinite(Xtr)] = -999.0
        ytr = train["label"].to_numpy()
        model = xgb_model(cols)
        model.fit(Xtr, ytr)
        return evaluate(model, test, cols, "all")

    baseline = fit_eval(features)
    group_results = [{"group": "baseline_all_25", "removed": None, **baseline}]
    for name, cols in GROUPS.items():
        keep = [c for c in features if c not in cols]
        r = fit_eval(keep)
        r["label"] = f"without_{name}"
        r["group"] = name
        r["removed"] = cols
        group_results.append(r)

    single = []
    for name, cols in list(GROUPS.items()) + [("energy_asymmetry", extra)]:
        r = fit_eval(cols)
        r["label"] = f"only_{name}"
        r["group"] = name
        r["features"] = cols
        single.append(r)

    with_asym = fit_eval(features + extra) if extra else None
    cuts = []
    for f in all_cols:
        c = simple_cut(test, f)
        if c:
            cuts.append(c)
    cuts.sort(key=lambda x: x["background_efficiency"] if x["background_efficiency"] is not None else 1e9)

    dist = {}
    for name, df in (("signal", data[data.label == 1]), ("zbb", data[data.label == 0])):
        dist[name] = {}
        for f in ["gg_energy_asymmetry", "gg_photon1_thrust_cos", "gg_photon2_thrust_cos",
                  "gg_photon1_energy", "gg_photon2_energy"]:
            v = df[f].to_numpy(float)
            v = v[np.isfinite(v)]
            dist[name][f] = {
                "median": float(np.median(v)) if len(v) else None,
                "q10": float(np.quantile(v, 0.1)) if len(v) else None,
                "q90": float(np.quantile(v, 0.9)) if len(v) else None,
            }
    out = {
        "schema_version": 1,
        "name": "gg_discriminant_review_20261217",
        "status": "bounded_existing_stage1_review_not_a_frozen_model",
        "seed": SEED,
        "split_rule": "sha1(seed:sample:file:event_entry) < 0.5 train, else test",
        "inputs": inputs,
        "counts": {
            "total": int(len(data)), "train": int(len(train)), "test": int(len(test)),
            "train_signal": int((train.label == 1).sum()), "train_zbb": int((train.label == 0).sum()),
            "test_signal": int((test.label == 1).sum()), "test_zbb": int((test.label == 0).sum()),
        },
        "features_25": features,
        "extra_features": extra,
        "groups": GROUPS,
        "baseline_all_25": baseline,
        "with_energy_asymmetry": with_asym,
        "group_ablation": group_results,
        "single_group": single,
        "simple_cuts_at_70pct_signal": cuts,
        "distributions": dist,
        "limitations": [
            "Bounded subset: 4 files per signal sample and 40 Zbb files, not the frozen 440-file slice.",
            "Nominal reference IDEA Stage-1 candidates; no detector-response scan in this ranking.",
            "Mass is not an input; truth is attached after candidate building as the evaluation label.",
            "No dedicated resolved or merged pi0 feature exists in the frozen BDT; those are treated by the separate pi0/eta veto and calorimeter emulator.",
            "The simple-cut comparison is univariate only; it is not a replacement for the multivariate model.",
        ],
    }
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    if a.fig:
        a.fig.parent.mkdir(parents=True, exist_ok=True)
        plot(out, a.fig)
    print(f"wrote {a.out} and {a.fig}")
    print("counts", out["counts"])
    for r in group_results:
        print(f"{r['label']:28s} AUC={r['auc']:.5f} bkg@70%={100*r['background_efficiency_at_70pct_signal']:.3f}%")
    print("with_asym", with_asym["auc"] if with_asym else None,
          with_asym["background_efficiency_at_70pct_signal"] if with_asym else None)
    print("top cuts", [(c["feature"], round(100*c["background_efficiency"],3)) for c in cuts[:5]])


if __name__ == "__main__":
    main()
