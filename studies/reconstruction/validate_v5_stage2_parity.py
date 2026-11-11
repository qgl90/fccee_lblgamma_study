#!/usr/bin/env python3
"""Compare Stage-2 feature vectors and RBDT scores with the training recipe."""

import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot
import xgboost as xgb

import audit_v5_bdt_features as audit


def flatten(values, mask):
    return np.asarray(ak.to_numpy(ak.flatten(ak.fill_none(values[mask], np.nan),
                                                axis=None)), dtype=np.float64)


def clean(values, feature):
    values = np.asarray(values, dtype=np.float64)
    values[~np.isfinite(values) | (values <= -998.)] = np.nan
    if feature.startswith("ft_"):
        values[values == -1.] = np.nan
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage2", type=Path, required=True,
                        help="Unfiltered one-file pilot made with --write-feature-columns")
    parser.add_argument("--xgboost-model", type=Path, required=True)
    parser.add_argument("--features-json", type=Path,
                        default=Path(__file__).with_name("v5_bdt_feature_schema.json.in"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--feature-atol", type=float, default=2e-7)
    parser.add_argument("--score-atol", type=float, default=2e-5)
    args = parser.parse_args()

    metadata = json.loads(args.features_json.read_text())
    features = metadata["features"]
    branches = {"lb_mass", "lb_truth_matched", "lb_lambda_slot"}
    for spec in audit.FEATURES.values():
        branches.update(spec["branches"])
    feature_columns = [f"v5_feature_{name}" for name in features]
    columns = sorted(branches | set(feature_columns) | {"v5_bdt_score"})
    print("[parity] reading pilot branches with Uproot (avoids materializing ROOT RVecs through AsNumpy)", flush=True)
    with uproot.open(args.stage2) as source:
        tree = source["events"]
        # Bound peak memory while still keeping all candidate vectors aligned.
        blocks = list(tree.iterate(expressions=columns, step_size="64 MB", library="ak"))
    expected_blocks, actual_blocks, score_blocks = [], [], []
    for block in blocks:
        truth = block["lb_truth_matched"] == 1
        expected_blocks.append(np.column_stack([
            clean(flatten(audit.make_values(block, name), truth), name)
            for name in features
        ]))
        actual_blocks.append(np.column_stack([
            clean(flatten(block[column], truth), name)
            for name, column in zip(features, feature_columns)
        ]))
        score_blocks.append(clean(flatten(block["v5_bdt_score"], truth), "v5_bdt_score"))
    expected = np.concatenate(expected_blocks, axis=0) if expected_blocks else np.empty((0, len(features)))
    actual = np.concatenate(actual_blocks, axis=0) if actual_blocks else np.empty((0, len(features)))
    scores = np.concatenate(score_blocks) if score_blocks else np.empty(0)
    if len(scores) != len(expected):
        raise RuntimeError("Score and feature candidate counts differ")

    checks = {}
    for i, feature in enumerate(features):
        left, right = actual[:, i], expected[:, i]
        close = np.isclose(left, right, rtol=1e-6,
                           atol=args.feature_atol, equal_nan=True)
        finite = np.isfinite(left) & np.isfinite(right)
        checks[feature] = {
            "mismatches": int(np.count_nonzero(~close)),
            "max_abs_difference": (float(np.max(np.abs(left[finite] - right[finite])))
                                   if np.any(finite) else None),
        }
    print("[parity] feature comparison complete; evaluating XGBoost", flush=True)
    classifier = xgb.XGBClassifier(max_depth=3)
    classifier.load_model(args.xgboost_model)
    xgb_scores = classifier.predict_proba(expected)[:, 1]
    delta = scores - xgb_scores
    score_close = np.isclose(scores, xgb_scores, rtol=1e-6,
                             atol=args.score_atol, equal_nan=True)
    eps = np.finfo(np.float64).eps
    margin_delta = (np.log(np.clip(scores, eps, 1. - eps) /
                           (1. - np.clip(scores, eps, 1. - eps))) -
                    np.log(np.clip(xgb_scores, eps, 1. - eps) /
                           (1. - np.clip(xgb_scores, eps, 1. - eps))))
    result = {
        "stage2": str(args.stage2.resolve()),
        "model": str(args.xgboost_model.resolve()),
        "training_reference": "audit_v5_bdt_features.make_values; this is the transform recipe used to build the training Parquet",
        "candidates_compared": len(scores), "feature_order": features,
        "features_match_training_recipe": all(v["mismatches"] == 0 for v in checks.values()),
        "feature_checks": checks,
        "rbdt_vs_xgboost": {
            "max_abs_score_difference": float(np.nanmax(np.abs(delta))),
            "rms_score_difference": float(np.sqrt(np.nanmean(delta**2))),
            "score_mismatches": int(np.count_nonzero(~score_close)),
            "logit_difference_quantiles": [float(x) for x in np.quantile(
                margin_delta[np.isfinite(margin_delta)], [0.01, 0.1, 0.5, 0.9, 0.99])],
            "logit_difference_rms": float(np.sqrt(np.nanmean(margin_delta**2))),
            "bdt_cut": 0.4,
            "cut_decision_mismatches": int(np.count_nonzero(
                (scores > 0.4) != (xgb_scores > 0.4))),
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"candidates_compared": len(scores),
                      "features_match_training_recipe": result["features_match_training_recipe"],
                      "rbdt_vs_xgboost": result["rbdt_vs_xgboost"],
                      "output": str(args.output)}, indent=2), flush=True)
    if not result["features_match_training_recipe"] or \
            result["rbdt_vs_xgboost"]["score_mismatches"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
