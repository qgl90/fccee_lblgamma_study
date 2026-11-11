#!/usr/bin/env python3
"""Write compact offline-selected and fixed-BDT candidate Parquets per sample.

Every input column is retained. The offline output adds pass_bdt; the BDT
output contains its passing rows. A frozen projection supplies the score cut.
"""

import argparse
import hashlib
import json
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--scored-dir", type=Path, required=True,
                    help="The model's scored_selected directory")
    ap.add_argument("--projection", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--max-zbb-shards", type=int, help="Development check only")
    args = ap.parse_args()
    prepared_path = args.prepared_dir / "summary.json"
    prepared = json.loads(prepared_path.read_text())
    projection = json.loads(args.projection.read_text())
    if Path(projection["prepared_manifest"]).resolve() != prepared_path.resolve() or \
            projection["scenario"] != prepared["scenario"]:
        raise ValueError("Projection and prepared sample differ")
    choice = projection.get("validation_choice")
    if not choice or "score" not in choice:
        raise ValueError("Projection has no validation-fixed BDT cut")
    cut = float(choice["score"])
    if not 0 <= cut <= 1:
        raise ValueError("Invalid BDT score cut")
    records = prepared["records"]
    if args.max_zbb_shards is not None:
        if args.max_zbb_shards < 1:
            ap.error("--max-zbb-shards must be positive")
        records = records[:1] + records[1:1+args.max_zbb_shards]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    destinations = {sample: {stage: args.output_dir / f"{sample}_{stage}.parquet"
                             for stage in ("offline", "bdt")}
                    for sample in ("signal", "zbb")}
    for paths in destinations.values():
        for path in paths.values():
            if path.exists():
                raise FileExistsError(f"Refusing to overwrite {path}")
    writers = {sample: {stage: None for stage in ("offline", "bdt")}
               for sample in ("signal", "zbb")}
    schemas = {}
    results = []
    try:
        for record in records:
            source_id = int(record["source_id"])
            sample = "signal" if source_id == -1 else "zbb"
            path = args.scored_dir / f"{sample}_{source_id}_selected.parquet"
            expected = int(record["stages"]["selected"]["candidates"])
            if not path.exists():
                if expected:
                    raise FileNotFoundError(path)
                continue
            table = pq.read_table(path)
            if table.num_rows != expected:
                raise ValueError(f"Selected candidate count changed in {path}")
            if "bdt_score" not in table.column_names or "pass_selected" not in table.column_names:
                raise ValueError(f"Missing score or offline flag in {path}")
            if "pass_bdt" in table.column_names:
                raise ValueError(f"pass_bdt already present in {path}")
            if not pc.all(table["pass_selected"]).as_py():
                raise ValueError(f"Offline-selected input contains failed candidates: {path}")
            table = table.append_column("pass_bdt", pc.greater_equal(table["bdt_score"], cut))
            selected = table.filter(table["pass_bdt"])
            metadata = {b"stage2_scenario": prepared["scenario"].encode(),
                        b"stage2_bdt_cut": repr(cut).encode(),
                        b"stage2_projection": str(args.projection).encode()}
            table = table.replace_schema_metadata(metadata)
            selected = selected.replace_schema_metadata(metadata)
            for stage, piece in (("offline", table), ("bdt", selected)):
                if sample not in schemas:
                    schemas[sample] = table.schema
                if piece.schema != schemas[sample]:
                    raise ValueError(f"Schema mismatch in {path}; inspect Stage-1/2 inputs")
                if writers[sample][stage] is None:
                    writers[sample][stage] = pq.ParquetWriter(
                        destinations[sample][stage], schemas[sample], compression="zstd")
                if piece.num_rows:
                    writers[sample][stage].write_table(piece)
            results.append({"sample": sample, "source_id": source_id,
                            "stage1_root": record["path"],
                            "scored_input": str(path),
                            "offline_candidates": table.num_rows,
                            "bdt_candidates": selected.num_rows,
                            "columns": len(table.column_names)})
            print(f"Assembled {sample}/{source_id}: {table.num_rows} offline, "
                  f"{selected.num_rows} after BDT", flush=True)
    finally:
        for stages in writers.values():
            for writer in stages.values():
                if writer is not None:
                    writer.close()
    for sample in ("signal", "zbb"):
        if sample not in schemas:
            raise ValueError(f"No selected {sample} candidates to assemble")
    denominators = dict(prepared.get("events_processed") or {})
    if args.max_zbb_shards is not None:
        denominators["zbb"] = sum(int(record["events_processed"])
                                  for record in records[1:])
    result = {"prepared_summary": str(prepared_path),
              "prepared_summary_sha256": digest(prepared_path),
              "projection": str(args.projection),
              "projection_sha256": digest(args.projection),
              "scenario": prepared["scenario"], "bdt_score_cut": cut,
              "limited_zbb_shards": args.max_zbb_shards is not None,
              "events_processed": denominators,
              "files": {sample: {stage: str(path) for stage, path in paths.items()}
                        for sample, paths in destinations.items()},
              "shards": results,
              "totals": {sample: {
                  "offline_candidates": sum(row["offline_candidates"] for row in results
                                            if row["sample"] == sample),
                  "bdt_candidates": sum(row["bdt_candidates"] for row in results
                                        if row["sample"] == sample)}
                  for sample in ("signal", "zbb")}}
    (args.output_dir / "manifest.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result["totals"], indent=2))


if __name__ == "__main__":
    main()
