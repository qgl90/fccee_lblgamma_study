#!/usr/bin/env python3
"""Flatten one RDF feature Snapshot into a candidate-level Parquet shard."""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd
import uproot

import audit_v5_bdt_features as audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--sample", choices=("zbb", "zcc", "zss", "signal"), required=True)
    parser.add_argument("--source-file", required=True,
                        help="Stage-1 ROOT input; read only its small processing counters")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    features = list(audit.FEATURES)
    output = {name: [] for name in features}
    output.update({name: [] for name in
                   ("sample", "label", "weight", "source_file", "event_entry",
                    "candidate_slot")})
    label = int(args.sample == "signal")
    with uproot.open(args.snapshot) as root:
        tree = root["events"]
        names = set(tree.keys())
        index_branch = "v5_candidate_indices"
        entry_branch = "v5_event_entry"
        feature_branches = {feature: f"v5_feature_{index}"
                            for index, feature in enumerate(features)}
        required = {index_branch, entry_branch, *feature_branches.values()}
        missing = sorted(required - names)
        if missing:
            raise RuntimeError(f"Snapshot is missing branches: {missing}")
        for block in tree.iterate(expressions=sorted(required), step_size="64 MB", library="ak"):
            index_rows = ak.to_list(block[index_branch])
            entry_rows = ak.to_list(block[entry_branch])
            values_by_feature = {feature: ak.to_list(block[branch])
                                 for feature, branch in feature_branches.items()}
            for row, indices in enumerate(index_rows):
                slots = np.asarray(indices, dtype=np.int32)
                count = len(slots)
                if not count:
                    continue
                output["sample"].extend([args.sample] * count)
                output["label"].extend([label] * count)
                output["weight"].extend([1.0] * count)
                output["source_file"].extend([args.source_file] * count)
                output["event_entry"].extend([int(entry_rows[row])] * count)
                output["candidate_slot"].extend(slots.tolist())
                for feature in features:
                    values = np.asarray(values_by_feature[feature][row], dtype=np.float64)
                    if len(values) != count:
                        raise RuntimeError(f"{feature}: {len(values)} values for {count} candidates")
                    values[~np.isfinite(values) | (values <= -998.)] = np.nan
                    if feature.startswith("ft_"):
                        values[values == -1.] = np.nan
                    output[feature].extend(values.tolist())

    frame = pd.DataFrame(output)
    with uproot.open(args.source_file) as source:
        tree = source["events"]
        events_processed = (int(source["eventsProcessed"].value)
                            if "eventsProcessed" in source else int(tree.num_entries))
        events_selected = (int(source["eventsSelected"].value)
                           if "eventsSelected" in source else int(tree.num_entries))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(args.output, index=False, compression="zstd")
    metadata = {"sample": args.sample, "source_file": args.source_file,
                "label": label, "candidate_weight": 1.0,
                "events_processed_file": events_processed,
                "events_selected_file": events_selected,
                "rows": len(frame), "features": features}
    args.output.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps({"output": str(args.output), "rows": len(frame)}, indent=2), flush=True)


if __name__ == "__main__":
    main()
