#!/usr/bin/env python3
"""Retrain the B -> gamma gamma BDT against all four Z -> qqbar flavours.

The frozen 2026-12-05 model (``train_mode_bdt.py --mode gg``) used only
Z -> bb as background.  Z -> cc/ss/ud were application samples, so the
light-flavour rejection shown on the old website was a consequence of the
Zbb-trained classifier, not a classifier trained to use the opposite-hemisphere
flavour tags against light flavours.

This module keeps the same signal samples and the same 25 inputs, but trains
against Zbb, Zcc, Zss and Zud with **equal total weight per flavour**.  The
weights are a training device, not physical yields; all physics projections
must use the measured per-flavour efficiency and the frozen production weights.

The custom split is the same event-hash rule as the frozen trainer, so the
reported test sample is disjoint in (sample, file, event_entry) from training.
Stage-1 Z samples already have the old storage cut BDT > 0.05; that denominator
is stated in the output and is not removed.

Inputs are the existing Stage-1 samples:
  signal: sig_v5_mva_gg/stage1/{bd2gammagamma,bs2gammagamma}
  Zbb:    zbb_v5_mva_gg/stage1/zbb, chunks 0-439
  Zcc:    zqq_v5_gg/stage1/zcc
  Zss:    zqq_v5_gg/stage1/zss
  Zud:    zqq_v5_gg/stage1/zud
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/mva"))
import train_mode_bdt as tm  # noqa: E402
sys.path.insert(0, str(REPO / "studies/reconstruction"))

EOS = tm.EOS
XRD = tm.XRD
SEED = tm.SEED
SIGNAL_STUDY = "sig_v5_mva_gg"
SIGNAL_SAMPLES = ("bd2gammagamma", "bs2gammagamma")
BACKGROUND = {"zbb": "zbb_v5_mva_gg", "zcc": "zqq_v5_gg",
              "zss": "zqq_v5_gg", "zud": "zqq_v5_gg"}
OLD_MODEL = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/zbb_v5_bdt_gg/model")
DEFAULT_MODEL = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_flavour_bdt_20261212/model")
DEFAULT_SUMMARY = REPO / "docs/data/gg_flavour_bdt_20261212.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_flavour_bdt_20261212.png"
CUTS = (0.05, 0.4, 0.9, 0.99, 0.999, 0.9999, 0.99995)


def files_in(directory: Path, max_files: int = 0):
    p = Path(directory)
    fs = sorted(p.glob("*.root"))
    if not fs:
        fs = [Path(x) for x in tm.eos_files(str(p))]
    return fs[:max_files] if max_files else fs


def _load_one(arg):
    path, sample, features, mass, truth_sel = arg
    return tm.load([str(path)], sample, features, tm.MODES["gg"]["prefix"], mass, truth_sel)


def load_jobs(jobs, features, workers: int):
    if workers <= 1:
        frames = [_load_one(j) for j in jobs]
    else:
        with ProcessPoolExecutor(workers) as ex:
            frames = list(ex.map(_load_one, jobs, chunksize=1))
    frames = [f for f in frames if len(f)]
    if not frames:
        raise RuntimeError("no candidates loaded")
    return pd.concat(frames, ignore_index=True)


def add_weights(tr, n_flavours):
    """Equal total weight per background flavour; signal total is one unit."""
    tr = tr.copy()
    s = int((tr.label == 1).sum())
    if not s or not n_flavours:
        raise RuntimeError("empty signal or background training sample")
    tr["weight"] = 0.0
    tr.loc[tr.label == 1, "weight"] = 1.0
    for fl, n in tr[tr.label == 0].groupby("sample").size().items():
        tr.loc[(tr.label == 0) & (tr["sample"] == fl), "weight"] = s / (n_flavours * float(n))
    return tr


def efficiency(df, cut, score="score"):
    s = df[df.label == 1][score] > cut
    return float(s.mean()) if len(s) else 0.0


def per_flavour(df, cut, score="score"):
    out = {}
    for fl in BACKGROUND:
        b = df[(df.label == 0) & (df["sample"] == fl)][score]
        out[fl] = {"eff": float((b > cut).mean()) if len(b) else 0.0,
                   "pass": int((b > cut).sum()), "n": int(len(b))}
    return out


def cut_at_signal_efficiency(df, target, score="score"):
    s = np.sort(df[df.label == 1][score].to_numpy())
    if not len(s):
        raise RuntimeError("no signal test candidates")
    # The smallest score that keeps at least `target` of the signal.
    idx = max(0, min(len(s) - 1, int(np.ceil((1.0 - target) * len(s)))))
    return float(s[idx])


def tag_only(df, threshold):
    out = {}
    for fl in BACKGROUND:
        b = df[(df.label == 0) & (df["sample"] == fl)]["gg_ft_B_other"]
        out[fl] = float((b > threshold).mean()) if len(b) else 0.0
    s = df[df.label == 1]["gg_ft_B_other"]
    out["signal"] = float((s > threshold).mean()) if len(s) else 0.0
    return out


def score_old(df, features, model_dir):
    import xgboost as xgb
    summary = json.loads((Path(model_dir) / "training_summary.json").read_text())
    if summary["features"] != features:
        raise RuntimeError("old model feature list differs")
    bst = xgb.Booster()
    bst.load_model(str(Path(model_dir) / "model.json"))
    X = df[features].to_numpy(np.float32)
    X[~np.isfinite(X)] = -999.0
    return bst.predict(xgb.DMatrix(X))


def plot(summary, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    te = summary["_test_frame"]
    cuts = np.geomspace(0.05, 0.99999, 180)
    colors = {"zbb": "#1f77b4", "zcc": "#ff7f0e", "zss": "#2ca02c", "zud": "#d62728"}
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8))
    ax = axs[0]
    for fl in BACKGROUND:
        b = te[(te.label == 0) & (te["sample"] == fl)]
        x = [efficiency(te, c) for c in cuts]
        y = [float((b.score > c).mean()) for c in cuts]
        ax.plot(x, y, color=colors[fl], label=fl)
        if "old_score" in te:
            y0 = [float((b.old_score > c).mean()) for c in cuts]
            ax.plot(x, y0, color=colors[fl], ls="--", lw=1, alpha=0.75)
    ax.set_yscale("log")
    ax.set_xlabel("signal test efficiency")
    ax.set_ylabel("background test efficiency")
    ax.set_title("ROC: mixed-flavour model (solid), Zbb-only model (dashed)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, frameon=False)

    ax = axs[1]
    targets = (0.99, 0.95)
    widths = 0.8 / (len(BACKGROUND) * len(targets))
    xpos = np.arange(len(targets))
    for j, fl in enumerate(BACKGROUND):
        for k, target in enumerate(targets):
            cut = summary["matched_signal_efficiency"][str(target)]["cut"]["new"]
            b = te[(te.label == 0) & (te["sample"] == fl)]
            y = float((b.score > cut).mean())
            ax.bar(xpos[k] + (j - (len(BACKGROUND) - 1) / 2) * widths, y, widths * 0.9,
                   color=colors[fl], label=fl if k == 0 else None)
    ax.set_xticks(xpos)
    ax.set_xticklabels([f"signal {t:.0%}" for t in targets])
    ax.set_ylabel("background efficiency at matched signal efficiency")
    ax.set_title("Per-flavour efficiency at fixed signal efficiency")
    ax.set_yscale("log")
    ax.grid(axis="y", alpha=0.2)
    ax.legend(fontsize=8, frameon=False)

    ax = axs[2]
    gain = summary["gain"]
    top = sorted(gain.items(), key=lambda kv: -kv[1])[:16][::-1]
    ax.barh([k for k, _ in top], [v for _, v in top], color="#4c78a8")
    ax.set_xlabel("XGBoost gain")
    ax.set_title("Feature importance: mixed-flavour model")
    ax.tick_params(axis="y", labelsize=7)
    ax.grid(axis="x", alpha=0.2)
    fig.tight_layout()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=DEFAULT_MODEL)
    ap.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    ap.add_argument("--fig", type=Path, default=DEFAULT_FIG)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--max-files", type=int, default=0, help="pilot cap per sample")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--trees", type=int, default=800)
    ap.add_argument("--depth", type=int, default=4)
    ap.add_argument("--lr", type=float, default=0.05)
    ap.add_argument("--no-rbdt", action="store_true")
    a = ap.parse_args()
    import xgboost as xgb

    feats = json.loads((REPO / "config/mode_bdt_features.json").read_text())["modes"]["gg"]["features"]
    mass = tm.MODES["gg"]["mass"]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    jobs = []
    for s in SIGNAL_SAMPLES:
        for f in files_in(Path(EOS) / SIGNAL_STUDY / "stage1" / s, a.max_files):
            jobs.append((f, s, feats, mass, "matched"))
    zbb = [f for f in files_in(Path(EOS) / "zbb_v5_mva_gg" / "stage1" / "zbb", 0)
           if tm.chunk_id(f) <= 439]
    if a.max_files:
        zbb = zbb[:a.max_files]
    jobs += [(f, "zbb", feats, mass, "unmatched") for f in zbb]
    for fl in ("zcc", "zss", "zud"):
        for f in files_in(Path(EOS) / BACKGROUND[fl] / "stage1" / fl, a.max_files):
            jobs.append((f, fl, feats, mass, "unmatched"))
    print(f"{len(jobs)} Stage-1 files; loading", flush=True)
    data = load_jobs(jobs, feats, a.workers)
    data["label"] = data["sample"].isin(SIGNAL_SAMPLES).astype(np.int8)
    data["split"] = tm.split_code(data["sample"], data["file"], data["event_entry"])
    for c in feats + [mass]:
        data[c] = pd.to_numeric(data[c], errors="coerce").replace([np.inf, -np.inf], np.nan).fillna(-999.0)
    counts = {}
    for code, name in ((0, "train"), (1, "validation"), (2, "test")):
        d = data[data.split == code]
        counts[name] = {fl: int((d["sample"] == fl).sum()) for fl in (*SIGNAL_SAMPLES, *BACKGROUND)}
    tr = data[data.split == 0].copy()
    tr = add_weights(tr, len(BACKGROUND))
    va = data[data.split == 1]
    clf = xgb.XGBClassifier(n_estimators=a.trees, max_depth=a.depth, learning_rate=a.lr,
                            subsample=0.8, colsample_bytree=0.8, tree_method="hist",
                            objective="binary:logistic", eval_metric="auc", random_state=SEED,
                            n_jobs=a.threads)
    clf.fit(tr[feats].to_numpy(np.float32), tr.label.to_numpy(), sample_weight=tr.weight.to_numpy(),
            eval_set=[(va[feats].to_numpy(np.float32), va.label.to_numpy())], verbose=False)
    clf.save_model(out / "model.json")
    data["score"] = clf.predict_proba(data[feats].to_numpy(np.float32))[:, 1]

    # Optional baseline: the same test events scored by the frozen Zbb-only model.
    old = Path(OLD_MODEL)
    if (old / "model.json").exists():
        try:
            data["old_score"] = score_old(data, feats, old)
        except Exception as exc:  # old model is diagnostic, not a physics input
            print(f"old-model score skipped: {exc}", flush=True)

    te = data[data.split == 2].copy()
    auc = {}
    for fl in BACKGROUND:
        b = te[te["sample"] == fl]
        auc[fl] = tm.auc(np.r_[np.ones((te.label == 1).sum()), np.zeros(len(b))],
                         np.r_[te[te.label == 1].score.to_numpy(), b.score.to_numpy()])
    eff = {str(c): {"signal": efficiency(te, c), **per_flavour(te, c)} for c in CUTS}
    matched = {}
    for target in (0.99, 0.95):
        cut = cut_at_signal_efficiency(te, target)
        matched[str(target)] = {"cut": {"new": cut}, "background": per_flavour(te, cut)}
        if "old_score" in te:
            cut0 = cut_at_signal_efficiency(te, target, "old_score")
            matched[str(target)]["cut"]["old"] = cut0
            matched[str(target)]["old_background"] = per_flavour(te, cut0, "old_score")
    tag = {str(t): tag_only(te, t) for t in (0.1, 0.2, 0.3, 0.5, 0.8)}
    imp = clf.get_booster().get_score(importance_type="gain")
    gain = {feats[int(k[1:])] if k.startswith("f") and k[1:].isdigit() else k: float(v)
            for k, v in imp.items()}
    summary = {
        "schema_version": 1,
        "name": "gg_flavour_bdt_20261212",
        "status": "retrained_named_model_not_a_frozen_reach",
        "mode": "gg",
        "prefix": "gg",
        "features": feats,
        "feature_source": "config/mode_bdt_features.json; definitions config/mva_features_v1.json",
        "features_excluded": "candidate mass, photon-energy/opening-angle mass-reconstructing set, pid_ok",
        "training": {
            "signal_study": SIGNAL_STUDY,
            "background_studies": {fl: f"{BACKGROUND[fl]}/stage1/{fl}" for fl in BACKGROUND},
            "background_weighting": "equal total weight per Z flavour; signal total weight = sum of background weights",
            "zbb_chunks": [0, 439],
            "files": len(jobs),
            "split_rule": "sha1(seed:sample:file basename:event_entry) -> <0.5 train, <0.75 validation, else test",
            "seed": SEED,
            "counts": counts,
        },
        "model": {"path": str(out), "xgboost": {"n_estimators": a.trees, "max_depth": a.depth,
                                                "learning_rate": a.lr, "subsample": 0.8,
                                                "colsample_bytree": 0.8, "version": xgb.__version__}},
        "auc_signal_vs_flavour": auc,
        "efficiency_vs_cut": eff,
        "matched_signal_efficiency": matched,
        "tag_only_gg_ft_B_other": tag,
        "gain": gain,
        "limitations": [
            "Z samples already have the old storage cut gg_bdt_score > 0.05; this denominator is not removed.",
            "Training weights equalize flavours and are not physical Z branching fractions.",
            "The test split is event-hash-disjoint, not a separate detector or generator campaign.",
            "This model is a named scenario; the frozen 2026-12-05 result is unchanged until reach is regenerated.",
            "No data/MC tag scale factor, no detector-response nuisance and no b-tag calibration are included.",
        ],
    }
    # Keep the full test frame only in memory for the figure; JSON must stay small.
    summary_for_json = {k: v for k, v in summary.items() if k != "_test_frame"}
    (out / "training_summary.json").write_text(json.dumps(summary_for_json, indent=1) + "\n")
    a.summary.parent.mkdir(parents=True, exist_ok=True)
    a.summary.write_text(json.dumps(summary_for_json, indent=1) + "\n")
    for code, name in ((0, "train"), (1, "validation"), (2, "test")):
        d = data[data.split == code]
        cols = ["sample", "file", "chunk", "event_entry", "candidate_slot", "label", "score", mass]
        if "old_score" in d:
            cols.append("old_score")
        d[cols].to_parquet(out / f"scores_{name}.parquet")
    if not a.no_rbdt:
        import ROOT  # noqa: F401
        from train_v5_weighted_bdt import export_tmva_rbdt  # type: ignore
        rpath = Path(export_tmva_rbdt(clf, feats, out))
        rpath.rename(out / "model_rbdt.root")
        print("wrote RBDT", out / "model_rbdt.root", flush=True)
    with open(out / "SHA256SUMS", "w") as fh:
        for f in sorted(out.glob("model*")):
            fh.write(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n")
    summary["_test_frame"] = te
    plot(summary, a.fig)
    print(json.dumps({"counts": counts, "auc": auc, "matched": {
        k: {fl: v["background"][fl]["eff"] for fl in BACKGROUND} for k, v in matched.items()}},
        indent=1))
    print("wrote", a.summary, "and", a.fig)


if __name__ == "__main__":
    main()
