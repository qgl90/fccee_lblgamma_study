#!/usr/bin/env python3
"""Flatten and audit each validated native Z->bb chunk in a fixed catalogue."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent


def process(record, output_dir):
    index = record["chunk_id"]
    stem = output_dir / f"chunk_{index:04d}"
    candidate = stem.with_name(stem.name + "_candidates.parquet")
    flat_summary = candidate.with_suffix(".summary.json")
    audit = stem.with_name(stem.name + "_rawpair_audit.parquet")
    audit_summary = audit.with_suffix(".json")
    log = stem.with_suffix(".log")
    outputs = (candidate, flat_summary, audit, audit_summary)
    if all(path.is_file() and path.stat().st_size for path in outputs):
        state = "reused"
    else:
        if any(path.exists() for path in outputs):
            raise ValueError(f"Partial output for chunk {index}; inspect {outputs}")
        flatten = [sys.executable, str(SCRIPT_DIR / "flatten_candidates.py"),
                   "--input", record["root"], "--output", str(candidate),
                   "--mode", "zbb", "--source-id", str(index),
                   "--chunk-events", "500"]
        offline = [sys.executable, str(SCRIPT_DIR / "offline_selection_audit.py"),
                   "--input", str(candidate), "--sample", "zbb",
                   "--max-events", "0", "--output-prefix", str(audit.with_suffix(""))]
        with log.open("w") as handle:
            for command in (flatten, offline):
                handle.write("command: " + " ".join(command) + "\n")
                handle.flush()
                subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT)
        state = "produced"
    flat = json.loads(flat_summary.read_text())
    report = json.loads(audit_summary.read_text())
    if (flat["source_id"] != index or flat["events"] != record["candidate_bearing_output_events"]
            or flat["candidates"] != report["baseline"]["candidates"]
            or report["baseline"]["candidate_bearing_events"] != flat["events"]):
        raise ValueError(f"Count or identity mismatch for chunk {index}")
    raw = report["scenarios"].get("all_raw_type22")
    if raw is None:
        raise ValueError(f"No raw pair list in chunk {index}")
    background = report["baseline"]["by_category"]["inclusive_zbb_other"]
    pi0_background = raw["stages"]["pi0"]["by_category"][
        "inclusive_zbb_other"]
    selected_background = raw["stages"]["pi0_then_eta"]["by_category"][
        "inclusive_zbb_other"]
    return {
        "chunk_id": index, "state": state,
        "events_processed": record["events_processed"],
        "candidate_bearing_events": flat["events"],
        "candidates": flat["candidates"],
        "truth_matched_candidates": flat["truth_matched_candidates"],
        "background_candidates": background["candidates"],
        "background_candidate_bearing_events": background["candidate_bearing_events"],
        "raw_pi0_background_candidates": pi0_background["candidates"],
        "raw_pi0_background_events": pi0_background["candidate_bearing_events"],
        "raw_pi0_then_eta_candidates": raw["stages"]["pi0_then_eta"]["candidates"],
        "raw_pi0_then_eta_candidate_bearing_events": raw["stages"]["pi0_then_eta"][
            "candidate_bearing_events"],
        "raw_pi0_then_eta_background_candidates": selected_background["candidates"],
        "raw_pi0_then_eta_background_events": selected_background[
            "candidate_bearing_events"],
        "candidate_parquet": str(candidate), "audit_parquet": str(audit),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--catalog", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--max-chunks", type=int,
                    help="Limit to the first N catalogued chunks for a trial")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.workers <= 0 or (args.max_chunks is not None and args.max_chunks <= 0):
        ap.error("Workers and max-chunks must be positive")
    catalog = json.loads(args.catalog.read_text())
    if catalog["invalid_chunks"] or len(catalog["schema_counts"]) != 1:
        raise ValueError("Catalogue has invalid chunks or mixed ROOT schemas")
    records = catalog["chunks"][:args.max_chunks]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(process, record, args.output_dir): record["chunk_id"]
                   for record in records}
        for future in as_completed(futures):
            item = future.result()
            results.append(item)
            print(f"chunk {item['chunk_id']}: {item['state']}, "
                  f"{item['candidates']} candidates", flush=True)
    results.sort(key=lambda item: item["chunk_id"])
    summary = {
        "catalog": str(args.catalog), "chunks": results,
        "chunk_count": len(results),
        "processed_events": sum(item["events_processed"] for item in results),
        "candidate_bearing_events": sum(item["candidate_bearing_events"] for item in results),
        "candidates": sum(item["candidates"] for item in results),
        "truth_matched_candidates": sum(item["truth_matched_candidates"] for item in results),
        "background_candidates": sum(item["background_candidates"] for item in results),
        "background_candidate_bearing_events": sum(
            item["background_candidate_bearing_events"] for item in results),
        "raw_pi0_background_candidates": sum(
            item["raw_pi0_background_candidates"] for item in results),
        "raw_pi0_background_events": sum(
            item["raw_pi0_background_events"] for item in results),
        "raw_pi0_then_eta_candidates": sum(item["raw_pi0_then_eta_candidates"]
                                            for item in results),
        "raw_pi0_then_eta_background_candidates": sum(
            item["raw_pi0_then_eta_background_candidates"] for item in results),
        "raw_pi0_then_eta_background_events": sum(
            item["raw_pi0_then_eta_background_events"] for item in results),
    }
    summary["nominal_background_candidates_per_processed_event"] = (
        summary["background_candidates"] / summary["processed_events"])
    summary["raw_pi0_then_eta_background_candidates_per_processed_event"] = (
        summary["raw_pi0_then_eta_background_candidates"] / summary["processed_events"])
    # Whole chunks, each containing distinct central source files, are the
    # resampling unit. This measures finite-MC variation, not production or
    # detector-model systematic uncertainty.
    if len(results) > 1:
        counts = np.asarray([[
            item["events_processed"], item["background_candidates"],
            item["raw_pi0_then_eta_background_candidates"]] for item in results],
            dtype=np.float64)
        rng = np.random.default_rng(20261001)
        indices = rng.integers(0, len(results), size=(5000, len(results)))
        sampled = counts[indices].sum(axis=1)
        ratios = {
            "nominal_background_candidates_per_processed_event": sampled[:, 1] / sampled[:, 0],
            "raw_pi0_then_eta_background_candidates_per_processed_event":
                sampled[:, 2] / sampled[:, 0],
            "raw_pi0_then_eta_conditional_background_retention":
                sampled[:, 2] / sampled[:, 1],
        }
        summary["chunk_bootstrap_95pct_intervals"] = {
            key: np.quantile(value, [0.025, 0.975]).tolist()
            for key, value in ratios.items()}
        summary["chunk_bootstrap_note"] = (
            "5000 fixed-seed resamples of complete Condor chunks; finite-MC variation only")
    path = args.output_dir / "processed_catalog_summary.json"
    path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({key: summary[key] for key in (
        "chunk_count", "processed_events", "candidate_bearing_events", "candidates",
        "truth_matched_candidates", "raw_pi0_then_eta_candidates")}, indent=2))


if __name__ == "__main__":
    main()
