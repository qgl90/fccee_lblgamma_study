#!/usr/bin/env python3
"""Join post-BDT Zbb candidate observables to the separately attached truth audit.

Truth is attached only after the reconstructed selection and fixed BDT cut.
The join uses source, event entry, and candidate slot and must be one-to-one.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


KEY = ["source_id", "event_entry", "candidate_slot"]
CHECK = ["lb_mass", "bdt_score", "truth_matched", "pass_eta", "min_pair"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth-rows", type=Path, required=True)
    parser.add_argument("--scored-dir", type=Path, required=True)
    parser.add_argument("--projection", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    truth = pd.read_parquet(args.truth_rows)
    if truth.duplicated(KEY).any():
        raise ValueError("Duplicate candidate keys in truth audit")
    cut = json.loads(args.projection.read_text())["validation_choice"]["score"]
    shards = []
    for source_id in sorted(truth.source_id.unique()):
        path = args.scored_dir / f"zbb_{source_id}_selected.parquet"
        scored = pd.read_parquet(path)
        scored = scored.loc[scored.bdt_score >= cut]
        if not scored.empty:
            shards.append(scored)
    scored = pd.concat(shards, ignore_index=True)
    if scored.duplicated(KEY).any():
        raise ValueError("Duplicate candidate keys in scored rows")
    if len(scored) != len(truth):
        raise ValueError(f"Selected/scored count {len(scored)} != truth count {len(truth)}")

    joined = scored.merge(truth, on=KEY, how="outer", validate="one_to_one",
                          indicator=True, suffixes=("", "_truth"))
    if not joined._merge.eq("both").all():
        raise ValueError("Some selected candidates have no truth audit or vice versa")
    joined = joined.drop(columns="_merge")
    for col in CHECK:
        right = joined[f"{col}_truth"]
        left = joined[col]
        if col in ("lb_mass", "bdt_score", "min_pair"):
            equal = np.isclose(left, right, atol=1e-6, rtol=1e-6, equal_nan=True)
        else:
            equal = left.eq(right)
        if not np.all(equal):
            raise ValueError(f"Scored/truth disagreement in {col}: {len(equal) - sum(equal)} rows")
        joined = joined.drop(columns=f"{col}_truth")
    joined = joined.sort_values(KEY).reset_index(drop=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / "post_bdt_zbb_candidates_with_truth.parquet"
    joined.to_parquet(output, index=False)
    joined.to_csv(args.output_dir / "post_bdt_zbb_candidates_with_truth.csv", index=False)
    summary = {
        "fixed_bdt_cut": cut,
        "candidate_rows": len(joined),
        "unique_event_keys": int(joined[["source_id", "event_entry"]].drop_duplicates().shape[0]),
        "direct_truth_matched": int(joined.truth_matched.eq(1).sum()),
        "nonmatched_background": int(joined.truth_matched.ne(1).sum()),
        "after_eta_candidate_rows": int(joined.pass_eta.sum()),
        "after_eta_nonmatched": int((joined.pass_eta & joined.truth_matched.ne(1)).sum()),
        "after_eta_direct": int((joined.pass_eta & joined.truth_matched.eq(1)).sum()),
        "column_count": len(joined.columns),
        "output": str(output),
    }
    (args.output_dir / "post_bdt_zbb_join_validation.json").write_text(
        json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
