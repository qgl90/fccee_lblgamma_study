#!/usr/bin/env python3
"""Aggregate completed gg_zbb_filtered chunks.

Reads every chunk_* directory under --root, checks its provenance hashes,
sums the attempt/retained/cut counters and concatenates candidates.parquet.
Incomplete chunks are listed, never silently treated as zero attempts.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


CUTS = ["0.4", "0.999", "0.9995", "0.9998", "0.9999", "0.99995"]


def _read_json(path: Path):
    return json.loads(path.read_text())


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(root: Path, out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    chunks = sorted(p for p in root.glob("chunk_*") if p.is_dir())
    complete, incomplete, checksum_mismatches = [], [], []
    frames = []
    attempts = retained = candidates = 0
    cuts = {c: 0 for c in CUTS}
    truth_by_cut: dict[str, dict[str, int]] = {c: {} for c in CUTS}
    score_min = None
    score_max = None

    for d in chunks:
        needed = ["filter_summary.json", "score_summary.json", "candidates.parquet", "provenance.json"]
        missing = [name for name in needed if not (d / name).is_file()]
        if missing:
            incomplete.append({"chunk": d.name, "missing": missing})
            continue
        fsum = _read_json(d / "filter_summary.json")
        ssum = _read_json(d / "score_summary.json")
        prov = _read_json(d / "provenance.json")
        for name, expected in prov.get("outputs_sha256", {}).items():
            p = d / name
            if p.is_file() and _sha256(p) != expected:
                checksum_mismatches.append({"chunk": d.name, "file": name})
        if prov.get("attempts") != fsum.get("attempts"):
            checksum_mismatches.append({"chunk": d.name, "file": "attempts"})
        complete.append(d.name)
        attempts += int(fsum.get("attempts", 0))
        retained += int(fsum.get("retained", 0))
        candidates += int(ssum.get("candidates", 0))
        for c in CUTS:
            cuts[c] += int(ssum.get("cuts", {}).get(c, 0))
            for cls, n in ssum.get("truth_classes_above_cut", {}).get(c, {}).items():
                truth_by_cut[c][cls] = truth_by_cut[c].get(cls, 0) + int(n)
        smin, smax = ssum.get("score_min"), ssum.get("score_max")
        if smin is not None:
            score_min = smin if score_min is None else min(score_min, smin)
        if smax is not None:
            score_max = smax if score_max is None else max(score_max, smax)
        df = pd.read_parquet(d / "candidates.parquet")
        if len(df):
            df = df.copy()
            df.insert(0, "chunk", d.name)
            frames.append(df)

    cand_cols = [
        "chunk", "job", "input_entry", "candidate_slot", "mass_gev", "score",
        "photon1_energy", "photon2_energy", "parent1_pdg", "parent2_pdg",
        "grandparent1_pdg", "grandparent2_pdg", "matched1", "matched2",
        "ancestry_class",
    ]
    if frames:
        all_cand = pd.concat(frames, ignore_index=True)
    else:
        all_cand = pd.DataFrame({c: [] for c in cand_cols})
    all_cand.to_parquet(out_dir / "filtered_candidates.parquet", index=False)

    mass_windows = {}
    for name, lo, hi in (("fit_4p6_6p0", 4.6, 6.0), ("tight_5p179_5p467", 5.179, 5.467)):
        w = all_cand[(all_cand["mass_gev"] >= lo) & (all_cand["mass_gev"] <= hi)]
        wcuts = {c: int((w["score"] > float(c)).sum()) for c in CUTS}
        wtruth = {}
        for c in CUTS:
            wc = w[w["score"] > float(c)]
            wtruth[c] = {str(k): int(v) for k, v in wc["ancestry_class"].value_counts().items()}
        mass_windows[name] = {
            "mass_min_gev": lo,
            "mass_max_gev": hi,
            "candidates": int(len(w)),
            "cuts": wcuts,
            "truth_classes_above_cut": wtruth,
        }

    summary = {
        "schema_version": 1,
        "root": str(root),
        "n_chunk_dirs": len(chunks),
        "n_complete": len(complete),
        "n_incomplete": len(incomplete),
        "attempts": attempts,
        "retained": retained,
        "filter_efficiency": retained / attempts if attempts else None,
        "events_with_candidates": int(len(all_cand[["chunk", "input_entry"]].drop_duplicates())) if len(all_cand) else 0,
        "candidates": candidates,
        "candidates_in_parquet": int(len(all_cand)),
        "cuts": cuts,
        "truth_classes_above_cut": truth_by_cut,
        "mass_windows": mass_windows,
        "score_min": score_min,
        "score_max": score_max,
        "complete_chunks": complete,
        "incomplete_chunks": incomplete,
        "checksum_mismatches": checksum_mismatches,
    }
    (out_dir / "filtered_campaign_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    out_dir = args.out_dir or args.root
    s = collect(args.root, out_dir)
    print(json.dumps({k: s[k] for k in (
        "n_chunk_dirs", "n_complete", "n_incomplete", "attempts", "retained",
        "filter_efficiency", "candidates", "candidates_in_parquet",
        "checksum_mismatches")}, indent=1))


if __name__ == "__main__":
    main()
