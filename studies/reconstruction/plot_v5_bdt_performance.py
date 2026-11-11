#!/usr/bin/env python3
"""Readable performance plots for a frozen v5 BDT, without refitting.

Loads the saved XGBoost model and the prepared 27-feature dataset, rebuilds the
same event-level split as train_v5_weighted_bdt.py (same seed and train
fraction) and scores the *test* partition only. Writes:
  roc_test_logx.png         signal vs background efficiency, log background axis,
                            combined mixture and each Z flavour (physical weights)
  score_test_expected.png   expected candidates per bin of 1-score (log), per flavour and signal,
                            scaled from the test partition to the full sample
  working_points_test.json  signal/background efficiencies, raw test counts and
                            scaled expected yields at fixed score thresholds
Expected yields refer to all Stage 1 training candidates (no offline mass/energy
cut beyond Stage 1). No threshold is chosen here; a cut must be fixed on the
validation partition.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve, roc_auc_score
from xgboost import XGBClassifier

import train_v5_weighted_bdt as train

plt.rcParams.update({"font.size": 11, "axes.labelsize": 12, "axes.titlesize": 12,
                     "legend.fontsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10})
COLORS = {"zbb": "#343a40", "zcc": "#8064a2", "zss": "#26966f", "signal": "#c0392b"}
CUTS = [0.4, 0.9, 0.99, 0.995, 0.999]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = json.loads((args.model_dir / "training_summary.json").read_text())
    features = summary["features"]
    frame = train.read_dataset(Path(summary["dataset"]).with_suffix(".parquet")
                               if summary["dataset"].endswith(".csv.gz") else Path(summary["dataset"]))
    frame = frame[frame["label"].isin((0, 1)) & np.isfinite(frame["weight"]) & (frame["weight"] > 0)].copy()
    frame = train.add_event_split(frame, summary["training_fraction_of_unique_events"], summary["seed"])
    key = ["sample", "source_file", "event_entry"]
    events = frame[key + ["split"]].drop_duplicates(key)
    test_fraction = (events.assign(t=events.split == "test").groupby("sample").t.mean()).to_dict()
    test = frame[frame.split == "test"].copy()
    expect = summary["counts_and_yields"]["test"]
    if len(test) != expect["candidates"] or int((test.label == 1).sum()) != expect["signal_candidates"]:
        raise ValueError("Rebuilt test partition differs from training_summary.json")
    model = XGBClassifier()
    model.load_model(args.model_dir / "v5_weighted_bdt_all27.json")
    test["score"] = model.predict_proba(train.matrix(test, features))[:, 1]
    auc = train.weighted_auc(test, test["score"].to_numpy())
    if abs(auc - summary["weighted_auc"]["test"]) > 1e-6:
        raise ValueError(f"Test AUC {auc} differs from summary {summary['weighted_auc']['test']}")
    test["expected"] = test["weight"] / test["sample"].map(test_fraction)

    # ROC with a log background-efficiency axis.
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    sig = test[test.label == 1]
    for name, bkg in [("Zbb+Zcc+Zss", test[test.label == 0])] + [
            (s.capitalize(), test[(test.label == 0) & (test["sample"] == s)]) for s in ("zbb", "zcc", "zss")]:
        part = pd.concat([sig, bkg])
        fpr, tpr, _ = roc_curve(part.label, part.score, sample_weight=part.weight)
        a = roc_auc_score(part.label, part.score, sample_weight=part.weight)
        ax.plot(np.clip(fpr, 1e-7, 1), tpr, lw=1.6, color=COLORS.get(name.lower(), "black"),
                label=f"{name}  (AUC = {a:.5f})")
    ax.set(xscale="log", xlim=(1e-6, 1), ylim=(0, 1.02), xlabel="Background efficiency (weighted candidates)",
           ylabel="Signal efficiency", title="v5 BDT, weighted test partition")
    ax.grid(alpha=.3, which="both")
    ax.legend(loc="lower right", frameon=False)
    fig.tight_layout(); fig.savefig(args.output_dir / "roc_test_logx.png", dpi=170); plt.close(fig)

    # Expected candidates per bin of 1 - score (log axis resolves the signal region).
    edges = np.geomspace(1e-6, 1., 37)
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    for s in ("zbb", "zcc", "zss", "signal"):
        part = test[test["sample"] == s]
        x = np.clip(1. - part.score.to_numpy(), 1e-6, 1.)
        h, _ = np.histogram(x, edges, weights=part.expected)
        ax.stairs(h, edges, color=COLORS[s], lw=1.6,
                  label=("Signal (truth-matched)" if s == "signal" else s.capitalize() + " (non-matched)"))
    for cut in (0.9, 0.99, 0.999):
        ax.axvline(1. - cut, color="0.6", ls=":", lw=1)
    ax.set(xscale="log", yscale="log", xlim=(1., 1e-6), xlabel="1 - BDT score",
           ylabel="Expected candidates / bin", title="Test partition scaled to full sample; dotted: score 0.9, 0.99, 0.999")
    ax.grid(alpha=.3, which="major"); ax.legend(frameon=False, loc="upper left")
    fig.tight_layout(); fig.savefig(args.output_dir / "score_test_expected.png", dpi=170); plt.close(fig)

    rows = []
    for cut in CUTS:
        row = {"score_cut": cut}
        for s in ("signal", "zbb", "zcc", "zss"):
            part = test[test["sample"] == s]
            sel = part.score > cut
            row[s] = {"raw_test_candidates": int(sel.sum()),
                      "efficiency_weighted": float(part.weight[sel].sum() / part.weight.sum()),
                      "expected_candidates": float(part.expected[sel].sum())}
        rows.append(row)
    # Background efficiency at fixed signal efficiency (weighted, test partition).
    sig = test[test.label == 1]
    order = np.argsort(-sig.score.to_numpy())
    cum = np.cumsum(sig.weight.to_numpy()[order]) / sig.weight.sum()
    at_fixed = {}
    for target in (0.6, 0.8, 0.9, 0.95):
        thr = float(sig.score.to_numpy()[order][np.searchsorted(cum, target)])
        entry = {"score_threshold": thr}
        for name, bkg in [("mixture", test[test.label == 0])] + [
                (s, test[(test.label == 0) & (test["sample"] == s)]) for s in ("zbb", "zcc", "zss")]:
            sel = bkg.score >= thr
            entry[name] = {"efficiency_weighted": float(bkg.weight[sel].sum() / bkg.weight.sum()),
                           "raw_test_candidates": int(sel.sum())}
        at_fixed[str(target)] = entry
    out = {"model_dir": str(args.model_dir), "test_auc": auc, "test_event_fraction_by_sample": test_fraction,
           "background_efficiency_at_fixed_signal_efficiency": at_fixed,
           "note": "Test partition only; expected = weight / test event fraction; all Stage 1 candidates; no cut adopted",
           "working_points": rows}
    (args.output_dir / "working_points_test.json").write_text(json.dumps(out, indent=1) + "\n")
    for r in rows:
        print(r["score_cut"], {s: (r[s]["raw_test_candidates"], round(r[s]["efficiency_weighted"], 5),
                                    f"{r[s]['expected_candidates']:.3g}") for s in ("signal", "zbb", "zcc", "zss")})


if __name__ == "__main__":
    main()
