#!/usr/bin/env python3
"""Attach a frozen offline XGBoost score to prepared candidate Parquet shards.

Use --table audit for all stage-1 candidates or --table selected for the
offline-selected candidates. The model's recorded feature order is enforced.
"""

import argparse
import json
from pathlib import Path

import train_offline_bdt as training
from xgboost import XGBClassifier


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--table", choices=("audit", "selected"), default="selected")
    ap.add_argument("--max-files", type=int, help="Development check only")
    args = ap.parse_args()
    manifest = json.loads((args.input_dir / "summary.json").read_text())
    model_info = json.loads((args.model_dir / "training_summary.json").read_text())
    if manifest["scenario"] != model_info["scenario"]:
        raise ValueError("Model and prepared table use different offline scenarios")
    training.FEATURES = model_info["features"]
    model = XGBClassifier()
    model.load_model(args.model_dir / "bdt_model.json")
    paths = sorted(args.input_dir.glob(f"*_{args.table}.parquet"))
    if not paths:
        raise ValueError(f"No {args.table} shards in {args.input_dir}")
    if args.max_files is not None:
        if args.max_files < 1:
            ap.error("--max-files must be positive")
        paths = paths[:args.max_files]
    training.score_files(model, paths, args.output_dir)
    (args.output_dir / "score_manifest.json").write_text(json.dumps({
        "input_manifest": str(args.input_dir / "summary.json"),
        "model_summary": str(args.model_dir / "training_summary.json"),
        "table": args.table,
        "features": training.FEATURES,
        "input_shards": len(paths),
        "output_dir": str(args.output_dir),
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
