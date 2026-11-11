#!/usr/bin/env python3
"""Train the proposed 27-input v5 BDT on a weighted candidate dataset.

The event-level split assigns 30% of unique events to training and divides the
remaining events equally between validation and test. The supplied physical
weights preserve the configured Zbb/Zcc/Zss mixture. Training weights are
normalized separately within signal and combined background so the rare
signal class remains represented in the classifier objective; physical
weights are retained for weighted metrics and post-training projections.
"""

import argparse
import gzip
import inspect
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve
from xgboost import XGBClassifier

try:
    import mplhep
except ImportError:
    mplhep = None
if mplhep is not None:
    plt.style.use(mplhep.style.LHCb2)


def read_dataset(path):
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    if path.name.endswith(".csv.gz"):
        return pd.read_csv(path, compression="gzip")
    return pd.read_csv(path)


def add_event_split(frame, train_fraction, seed):
    # pandas hashes rows deterministically; all candidates from one event share
    # the same key and therefore cannot leak across train/validation/test.
    key = frame[["sample", "source_file", "event_entry"]].astype(str)
    hashes = pd.util.hash_pandas_object(key, index=False).to_numpy(dtype=np.uint64)
    rng_salt = np.uint64(seed)
    fraction = ((hashes ^ rng_salt) % np.uint64(10_000)) / 10_000.
    train_edge = train_fraction
    valid_edge = train_fraction + (1. - train_fraction) / 2.
    frame = frame.copy()
    frame["split"] = np.where(fraction < train_edge, "train",
                              np.where(fraction < valid_edge, "validation", "test"))
    return frame


def normalize_class_weights(frame):
    """Equalize classes and keep the total weight on the candidate-count scale.

    Scaling the sum to N candidates is important because XGBoost's
    ``min_child_weight`` is a Hessian-sum threshold and is not invariant under
    arbitrary global rescaling of sample weights.
    """
    physical = frame["weight"].to_numpy(dtype=np.float64)
    labels = frame["label"].to_numpy(dtype=np.int8)
    out = np.zeros(len(frame), dtype=np.float64)
    for label in (0, 1):
        mask = labels == label
        total = physical[mask].sum()
        if total <= 0:
            raise ValueError(f"Class {label} has no positive physical weight")
        out[mask] = 0.5 * len(frame) * physical[mask] / total
    return out


def matrix(frame, features):
    return frame[features].replace([np.inf, -np.inf], np.nan).to_numpy(dtype=np.float32)


def weighted_auc(frame, score):
    return float(roc_auc_score(frame["label"], score,
                               sample_weight=frame["weight"]))


def plot_test_scores(test, score, output_dir):
    edges = np.linspace(0., 1., 51)
    fig, ax = plt.subplots(figsize=(9, 6))
    colors = {"zbb": "#4477AA", "zcc": "#EE6677", "zss": "#228833"}
    for sample in ("zbb", "zcc", "zss"):
        mask = test["sample"].to_numpy() == sample
        if not np.any(mask):
            continue
        hist, _ = np.histogram(score[mask], bins=edges,
                               weights=test.loc[mask, "weight"])
        ax.stairs(hist, edges, color=colors[sample], linewidth=1.6,
                  label=f"{sample.upper()} expected background")
    ax.set_yscale("log")
    ax.set_xlabel("BDT signal score")
    ax.set_ylabel("Expected background candidates / bin")
    ax.grid(axis="y", alpha=.25)
    ax.legend(frameon=False)
    ax2 = ax.twinx()
    sig_mask = test["label"].to_numpy() == 1
    hist_sig, _ = np.histogram(score[sig_mask], bins=edges,
                               weights=test.loc[sig_mask, "weight"])
    ax2.stairs(hist_sig, edges, color="#AA3377", linewidth=1.8,
               label="Expected signal")
    ax2.set_ylabel("Expected signal candidates / bin", color="#AA3377")
    ax2.tick_params(axis="y", colors="#AA3377")
    handles, labels = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(handles + h2, labels + l2, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(output_dir / "test_score_physical_yields.png", dpi=180)
    plt.close(fig)


def weighted_correlation(frame, features):
    """Pairwise weighted Pearson matrix using physical mixture weights."""
    values = frame[features].replace([np.inf, -np.inf], np.nan).to_numpy(float)
    weights = frame["weight"].to_numpy(float)
    row_weights = np.where(np.isfinite(weights) & (weights > 0), weights, 0.)
    valid = np.isfinite(values) & (row_weights[:, None] > 0)
    clean = np.where(valid, values, 0.)
    weighted_valid = valid * row_weights[:, None]
    sum_w = valid.T @ weighted_valid
    sum_x = clean.T @ weighted_valid
    sum_x2 = (clean * clean).T @ weighted_valid
    sum_xy = clean.T @ (clean * row_weights[:, None])
    with np.errstate(divide="ignore", invalid="ignore"):
        covariance = sum_xy - sum_x * sum_x.T / sum_w
        variance_x = sum_x2 - sum_x * sum_x / sum_w
        variance_y = variance_x.T
        result = covariance / np.sqrt(np.maximum(variance_x, 0.) *
                                      np.maximum(variance_y, 0.))
    result[(sum_w <= 0) | ~np.isfinite(result)] = np.nan
    return pd.DataFrame(result, index=features, columns=features)


def plot_feature_distributions(frame, features, output_dir):
    from matplotlib.backends.backend_pdf import PdfPages
    colors = {"zbb": "#343a40", "zcc": "#8064a2", "zss": "#26966f",
              "signal": "#d94f70"}
    with PdfPages(output_dir / "feature_distributions_physical_weights.pdf") as pdf:
        for feature in features:
            fig, ax = plt.subplots(figsize=(8, 5.4))
            for sample in ("zbb", "zcc", "zss", "signal"):
                part = frame[frame["sample"] == sample]
                x = part[feature].to_numpy(float)
                w = part["weight"].to_numpy(float)
                valid = np.isfinite(x) & np.isfinite(w) & (w > 0)
                if not valid.any():
                    continue
                lo, hi = np.nanquantile(x[valid], [0.005, 0.995])
                if not np.isfinite(lo+hi) or lo >= hi:
                    continue
                edges = np.linspace(lo, hi, 41)
                hist, _ = np.histogram(x[valid], bins=edges, weights=w[valid])
                ax.stairs(hist, edges, color=colors[sample], linewidth=1.6,
                          label=sample.upper())
            ax.set_yscale("log")
            ax.set_xlabel(feature)
            ax.set_ylabel("Expected candidates / bin (physical weights)")
            ax.grid(axis="y", alpha=.25)
            ax.legend(frameon=False, ncol=2)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
            print(f"[plots] feature distributions: {feature}", flush=True)


def plot_correlations(frame, features, output_dir):
    matrices = {
        "signal": weighted_correlation(frame[frame.label == 1], features),
        "background_mixture": weighted_correlation(frame[frame.label == 0], features),
    }
    for name, corr in matrices.items():
        corr.to_csv(output_dir / f"correlation_{name}_weighted.csv")
        fig, ax = plt.subplots(figsize=(12, 10))
        im = ax.imshow(corr, vmin=-1, vmax=1, cmap="coolwarm")
        ax.set_xticks(range(len(features)), features, rotation=90, fontsize=6)
        ax.set_yticks(range(len(features)), features, fontsize=6)
        ax.set_title(f"{name.replace('_', ' ').title()} weighted feature correlations")
        fig.colorbar(im, ax=ax, label="Weighted Pearson correlation")
        fig.tight_layout()
        fig.savefig(output_dir / f"correlation_{name}_weighted.png", dpi=180)
        plt.close(fig)
        print(f"[plots] correlation matrix: {name}", flush=True)


def plot_rocs(test, score, output_dir):
    fig, ax = plt.subplots(figsize=(7.5, 6))
    groups = [("Combined Zbb+Zcc+Zss", np.ones(len(test), dtype=bool), "#222222")]
    groups.extend((sample.upper(), test["sample"].to_numpy() == sample, color)
                  for sample, color in (("zbb", "#343a40"), ("zcc", "#8064a2"),
                                        ("zss", "#26966f")))
    labels = test.label.to_numpy()
    for name, mask, color in groups:
        keep = mask | (labels == 1)
        if len(np.unique(labels[keep])) < 2:
            continue
        fpr, tpr, _ = roc_curve(labels[keep], score[keep],
                                sample_weight=test.weight.to_numpy()[keep])
        auc = roc_auc_score(labels[keep], score[keep],
                            sample_weight=test.weight.to_numpy()[keep])
        ax.plot(fpr, tpr, color=color, label=f"{name} (AUC={auc:.4f})")
    ax.plot([0, 1], [0, 1], color="0.6", linestyle="--", linewidth=1)
    ax.set(xlabel="Background efficiency", ylabel="Signal efficiency",
           xlim=(0, 1), ylim=(0, 1), title="Weighted test ROC")
    ax.grid(alpha=.25)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(output_dir / "weighted_roc_test.png", dpi=180)
    plt.close(fig)


def export_tmva_rbdt(model, features, output_dir):
    """Write the XGBoost model in ROOT's RBDT-readable format."""
    import ROOT
    ROOT.gROOT.SetBatch(True)
    # ROOT's bundled SaveXGBoost pythonization expects base_score to be a
    # scalar. XGBoost >= 3 serializes it as a one-element list ("[5E-1]").
    # Normalize that representation for this call while retaining its value.
    try:
        from ROOT._pythonization._tmva import _tree_inference
        original_get_basescore = _tree_inference.get_basescore

        def get_basescore_compatible(xgb_model):
            raw = json.loads(xgb_model.get_booster().save_config())[
                "learner"]["learner_model_param"]["base_score"]
            if isinstance(raw, str) and raw.startswith("["):
                values = json.loads(raw)
                if len(values) != 1:
                    raise ValueError(f"Expected one binary base_score, got {raw}")
                return float(values[0])
            return float(raw)

        _tree_inference.get_basescore = get_basescore_compatible
    except (ImportError, AttributeError):
        original_get_basescore = None
    model_path = output_dir / "v5_weighted_bdt_rbdt.root"
    try:
        ROOT.TMVA.Experimental.SaveXGBoost(
            model, "v5_weighted_bdt", str(model_path), num_inputs=len(features))
    finally:
        if original_get_basescore is not None:
            _tree_inference.get_basescore = original_get_basescore
    variable_list = ROOT.TList()
    variable_list.SetName("variables")
    for feature in features:
        variable_list.Add(ROOT.TObjString(feature))
    root_file = ROOT.TFile.Open(str(model_path), "UPDATE")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Could not reopen TMVA model file {model_path}")
    root_file.WriteObject(variable_list, "variables")
    root_file.Close()
    return model_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True,
                        help="27-feature dataset from audit_v5_bdt_features.py")
    parser.add_argument("--features-json", type=Path,
                        help="Defaults to selected_features.json beside the dataset")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--train-fraction", type=float, default=.30)
    parser.add_argument("--seed", type=int, default=314159)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--estimators", type=int, default=900)
    parser.add_argument("--max-depth", type=int, default=3)
    parser.add_argument("--load-model", type=Path,
                        help="Skip fitting and finish metrics/plots from this trained XGBoost JSON")
    args = parser.parse_args()
    if not 0.05 <= args.train_fraction <= 0.8:
        parser.error("--train-fraction must be between 0.05 and 0.8")
    if args.threads < 1 or args.estimators < 1 or args.max_depth < 1:
        parser.error("--threads, --estimators, and --max-depth must be positive")

    features_json = args.features_json or args.dataset.parent / "selected_features.json"
    feature_metadata = json.loads(features_json.read_text())
    features = feature_metadata["features"]
    if len(features) != 27:
        raise ValueError(f"Expected all 27 proposed variables, got {len(features)}")
    frame = read_dataset(args.dataset)
    print(f"[data] loaded {len(frame):,} candidate rows", flush=True)
    required = set(features) | {"sample", "label", "weight", "source_file",
                                "event_entry", "candidate_slot"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError(f"Training dataset is missing columns: {missing}")
    frame = frame[frame["label"].isin((0, 1)) &
                  np.isfinite(frame["weight"]) & (frame["weight"] > 0)].copy()
    frame = add_event_split(frame, args.train_fraction, args.seed)
    train = frame[frame["split"] == "train"].copy()
    validation = frame[frame["split"] == "validation"].copy()
    test = frame[frame["split"] == "test"].copy()
    for name, partition in (("train", train), ("validation", validation), ("test", test)):
        if set(partition["label"].astype(int)) != {0, 1}:
            raise ValueError(f"{name} split does not contain both classes")

    if args.load_model:
        model = XGBClassifier()
        model.load_model(args.load_model)
        print(f"[model] loaded existing fit from {args.load_model}", flush=True)
    else:
        train_weight = normalize_class_weights(train)
        validation_weight = normalize_class_weights(validation)
        model_options = dict(
            n_estimators=args.estimators, max_depth=args.max_depth,
            learning_rate=.04, subsample=.8, colsample_bytree=.85,
            min_child_weight=5, tree_method="hist", objective="binary:logistic",
            eval_metric="auc",
            random_state=args.seed, n_jobs=args.threads,
        )
        fit_options = {}
        if "early_stopping_rounds" in inspect.signature(XGBClassifier.fit).parameters:
            fit_options["early_stopping_rounds"] = 50
        else:
            model_options["early_stopping_rounds"] = 50
        model = XGBClassifier(**model_options)
        print("[fit] starting XGBoost training", flush=True)
        model.fit(matrix(train, features), train["label"].astype(int),
                  sample_weight=train_weight,
                  eval_set=[(matrix(validation, features),
                             validation["label"].astype(int))],
                  sample_weight_eval_set=[validation_weight], verbose=False,
                  **fit_options)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    model_path = args.output_dir / "v5_weighted_bdt_all27.json"
    model.save_model(model_path)
    rbdt_path = export_tmva_rbdt(model, features, args.output_dir)
    scores = {
        # Predict each split separately to limit the temporary feature matrix.
        "train": model.predict_proba(matrix(train, features))[:, 1],
        "validation": model.predict_proba(matrix(validation, features))[:, 1],
        "test": model.predict_proba(matrix(test, features))[:, 1],
    }
    print("[metrics] model scores computed; generating plots", flush=True)
    partitions = {"train": train, "validation": validation, "test": test}
    auc = {name: weighted_auc(partition, scores[name])
           for name, partition in partitions.items()}
    auc_vs_flavour = {}
    test_score = scores["test"]
    for sample in ("zbb", "zcc", "zss"):
        mask = (test["sample"].to_numpy() == sample) & (test["label"].to_numpy() == 0)
        if np.any(mask):
            subset = test.loc[mask].copy()
            subset["label"] = 0
            sig_subset = test[test["label"] == 1].copy()
            pair = pd.concat([sig_subset, subset], ignore_index=True)
            pair_scores = np.r_[test_score[test["label"].to_numpy() == 1],
                                test_score[mask]]
            auc_vs_flavour[sample] = weighted_auc(pair, pair_scores)

    importance = pd.DataFrame({"feature": features,
                               "gain_importance": model.feature_importances_})
    importance.sort_values("gain_importance", ascending=False).to_csv(
        args.output_dir / "feature_importance.csv", index=False)
    plot_feature_distributions(frame, features, args.output_dir)
    plot_correlations(frame, features, args.output_dir)
    plot_rocs(test, test_score, args.output_dir)
    plot_test_scores(test, test_score, args.output_dir)

    event_key = ["sample", "source_file", "event_entry"]
    total_events = frame[event_key].drop_duplicates().shape[0]
    counts = {name: {
        "candidates": len(partition),
        "unique_events": int(partition[event_key].drop_duplicates().shape[0]),
        "unique_events_fraction": float(
            partition[event_key].drop_duplicates().shape[0] / total_events),
        "signal_candidates": int((partition["label"] == 1).sum()),
        "background_candidates": int((partition["label"] == 0).sum()),
        "physical_signal_yield": float(partition.loc[partition.label == 1, "weight"].sum()),
        "physical_background_yield": float(partition.loc[partition.label == 0, "weight"].sum()),
    } for name, partition in partitions.items()}
    summary = {
        "model": str(model_path), "rbdt_model": str(rbdt_path),
        "rbdt_inference": {
            "class": "TMVA::Experimental::RBDT<>",
            "reader_example": f'TMVA::Experimental::RBDT<> bdt("v5_weighted_bdt", "{rbdt_path}");',
            "compute_example": "auto computeModel = TMVA::Experimental::Compute<27, float>(bdt);",
            "features_object": "variables TList in the ROOT model file",
        },
        "dataset": str(args.dataset),
        "features_json": str(features_json), "features": features,
        "feature_definitions": feature_metadata.get("feature_definitions", {}),
        "n_features": len(features), "all_proposed_features_used": True,
        "training_fraction_of_unique_events": args.train_fraction,
        "holdout_fractions": {"validation": (1.-args.train_fraction)/2.,
                              "test": (1.-args.train_fraction)/2.},
        "split_key": ["sample", "source_file", "event_entry"],
        "weighting": {
            "training": "physical per-sample weights normalized to equal total signal and background class weights in each split; relative Zbb/Zcc/Zss weights preserved",
            "projection": "original physical per-candidate weights from the Stage-1 comparison config",
        },
        "best_iteration": int(model.best_iteration), "weighted_auc": auc,
        "weighted_auc_signal_vs_each_background": auc_vs_flavour,
        "counts_and_yields": counts,
        "samples_in_input": sorted(frame["sample"].unique().tolist()),
        "background_mixture": feature_metadata.get("normalization"),
        "correlations_are_not_pruned": True,
        "mass_and_angle_features_excluded": True,
        "seed": args.seed,
        "xgboost": {"estimators": args.estimators, "max_depth": args.max_depth,
                    "threads": args.threads},
    }
    (args.output_dir / "training_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n")
    print(json.dumps({"model": str(model_path), "features": len(features),
                      "counts": counts, "weighted_auc": auc,
                      "weighted_auc_signal_vs_each_background": auc_vs_flavour,
                      "output": str(args.output_dir)}, indent=2), flush=True)


if __name__ == "__main__":
    main()
