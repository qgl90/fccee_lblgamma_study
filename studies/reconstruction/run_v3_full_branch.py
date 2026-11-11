#!/usr/bin/env python3
"""Make full-branch scored Stage-2 tables from a frozen v3 preparation/model."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

import pyarrow.parquet as pq


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--projection", type=Path)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.workers < 1:
        ap.error("--workers must be positive")
    summary = json.loads((args.prepared_dir / "summary.json").read_text())
    records = summary["records"]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    scored_dir = args.output_dir / "scored_audit"
    score_manifest = scored_dir / "score_manifest.json"
    scored_complete = False
    if score_manifest.is_file():
        details = json.loads(score_manifest.read_text())
        scored_complete = (details.get("input_shards") == len(records) and
                           len(list(scored_dir.glob("*_audit.parquet"))) == len(records))
    if not scored_complete:
        subprocess.run([sys.executable, "studies/reconstruction/apply_offline_bdt.py",
                        "--input-dir", str(args.prepared_dir), "--model-dir",
                        str(args.model_dir), "--table", "audit", "--output-dir",
                        str(scored_dir)], check=True)
    flat_dir = args.output_dir / "flat"
    flat_dir.mkdir(exist_ok=True)
    def flatten(record):
        source_id = record["source_id"]
        stem = f"signal_{source_id}" if source_id == -1 else f"zbb_{source_id}"
        output = flat_dir / f"{stem}.parquet"
        if output.is_file() and pq.read_metadata(output).num_rows == record["stages"]["stage1"]["candidates"]:
            return stem, "reused"
        command = [sys.executable, "studies/reconstruction/flatten_candidates.py",
                   "--input", record["path"], "--mode",
                   "gamma" if source_id == -1 else "zbb", "--source-id",
                   str(source_id), "--output", str(output)]
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        if pq.read_metadata(output).num_rows != record["stages"]["stage1"]["candidates"]:
            raise ValueError(f"Flattened candidate count differs for {stem}")
        return stem, "written"
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(flatten, item): item for item in records}
        for i, future in enumerate(as_completed(futures), 1):
            stem, status = future.result()
            if i % 25 == 0 or i == len(records):
                print(f"Flattened {i}/{len(records)} Stage-1 sources ({stem}: {status})",
                      flush=True)
    command = [sys.executable, "studies/reconstruction/materialize_stage2_candidates.py",
               "--flat-dir", str(flat_dir), "--prepared-dir", str(args.prepared_dir),
               "--scored-audit-dir", str(scored_dir), "--output-dir",
               str(args.output_dir / "full_stage2"), "--resume"]
    if args.projection:
        command += ["--projection", str(args.projection)]
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
