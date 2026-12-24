#!/usr/bin/env python3
"""Assemble the first N files per sample from the all-inventory Parquet shards."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import audit_v5_bdt_features as audit
import plot_v5_weighted_stage1_comparison as plotter


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet-root", type=Path, default=Path(
        "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/"
        "stage1_v5_training_parquet_20261007"))
    parser.add_argument("--max-files", type=int, default=100,
                        help="Training cap per sample (default: 100; ignored with --all-files)")
    parser.add_argument("--all-files", action="store_true",
                        help="Use every available Parquet shard for each sample")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--config", type=Path,
                        default=Path("config/stage1_v5_weighted_comparison.json"))
    args = parser.parse_args()
    if args.max_files < 1:
        parser.error("--max-files must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cfg = json.loads(args.config.read_text())
    br = cfg["branching_fractions"]
    numerators = {
        "zbb": cfg["N_Z"] * br["Zbb"],
        "zcc": cfg["N_Z"] * br["Zcc"],
        "zss": cfg["N_Z"] * br["Zss"],
        "signal": (cfg["N_Z"] * br["Zbb"] * 2. * cfg["f_Lambdab_per_b"] *
                   br["Lb_to_Lambda_gamma"] * br["Lambda_to_p_pi"]),
    }
    parts = []
    sample_summary = {}
    for sample in (*plotter.BG_ORDER, "signal"):
        inventory_paths = plotter.root_files(sample, plotter.DEFAULT_DIRS[sample])
        if not inventory_paths:
            parser.error(f"No Stage-1 inputs found for {sample}")
        records = []
        skipped = []
        recovered_sidecars = []
        for source in inventory_paths:
            source_id = f"{source.parent.name}__{source.stem}"
            shard = args.parquet_root / sample / f"{source_id}.parquet"
            sidecar = shard.with_suffix(".json")
            if not shard.is_file():
                skipped.append(source_id)
                continue
            if sidecar.is_file():
                metadata = json.loads(sidecar.read_text())
            else:
                # Some successful uploads left a Parquet without its JSON.
                # Recover only the small generated-event counter from the
                # matching Stage-1 ROOT input so the shard can still be used.
                counters = plotter.read_stage1_counters(source)
                metadata = {"events_processed_file": counters["events_processed"]}
                recovered_sidecars.append(source_id)
            records.append((shard, metadata))
            if not args.all_files and len(records) == args.max_files:
                break
        if not records:
            parser.error(f"{sample}: no available Parquet shards found")
        if not args.all_files and len(records) < args.max_files:
            parser.error(f"{sample}: only {len(records)} complete Parquet shards found; "
                         f"need {args.max_files}")
        selection = "all available" if args.all_files else f"first {len(records)} available"
        print(f"[{sample.upper()}] selected {selection} Parquet shards; "
              f"skipped {len(skipped)} inputs with no shard; "
              f"recovered {len(recovered_sidecars)} missing sidecars",
              flush=True)
        selected_events = sum(int(meta["events_processed_file"]) for _, meta in records)
        if selected_events <= 0:
            raise ValueError(f"No processed events recorded for {sample}")
        rows = []
        for shard, _ in records:
            rows.append(pd.read_parquet(shard))
        frame = pd.concat(rows, ignore_index=True)
        # Shards are deliberately unweighted. Normalize this chosen training
        # subset to its own generated-event denominator here; the full
        # inventory uses the same rule when --max-files covers all files.
        frame["weight"] = numerators[sample] / selected_events
        parts.append(frame)
        sample_summary[sample] = {
            "files_used": len(records), "events_processed_used": selected_events,
            "events_processed_training_subset": selected_events,
            "inputs_without_parquet_skipped": skipped,
            "sidecars_recovered_from_stage1": recovered_sidecars,
            "candidate_rows": len(frame),
            "candidate_weight": numerators[sample] / selected_events,
        }
        print(f"[{sample.upper()}] files={len(records)}; candidates={len(frame):,}; "
              f"processed events={selected_events:,}; candidate weight="
              f"{numerators[sample] / selected_events:.8g}", flush=True)

    dataset = pd.concat(parts, ignore_index=True)
    features = list(audit.FEATURES)
    stage_label = "all" if args.all_files else "pilot"
    dataset_path = args.output_dir / f"v5_stage1_bdt_{stage_label}_27features.parquet"
    dataset.to_parquet(dataset_path, index=False, compression="zstd")
    # Key4hep's ROOT/XGBoost environment may not include a Parquet engine.
    # Keep a compressed CSV copy beside the canonical Parquet dataset so the
    # training and TMVA RBDT export can run in that environment.
    csv_path = args.output_dir / f"v5_stage1_bdt_{stage_label}_27features.csv.gz"
    dataset.to_csv(csv_path, index=False, compression="gzip")
    selected = features
    feature_info = {
        "feature_set_name": "v5_stage1_user_proposed_27_features",
        "training_scope": "all available Parquet shards" if args.all_files else "capped pilot",
        "features": selected, "dataset_path": str(dataset_path),
        "training_csv_path": str(csv_path),
        "samples": sample_summary, "normalization": cfg,
        "all_proposed_features_used": True,
        "pi0_eta_veto_applied": False,
        "stage": "Stage-1 candidates only; offline vetoes are deferred",
        "weights": "Each sample is normalized using its included shards' eventsProcessed sum; Zbb/Zcc/Zss retain configured branching-fraction weighting.",
    }
    (args.output_dir / "selected_features.json").write_text(
        json.dumps(feature_info, indent=2) + "\n")
    print(json.dumps({"dataset": str(dataset_path), "training_csv": str(csv_path),
                      "rows": len(dataset),
                      "features": len(features), "samples": sample_summary},
                     indent=2), flush=True)


if __name__ == "__main__":
    main()
