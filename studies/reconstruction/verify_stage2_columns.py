#!/usr/bin/env python3
"""Check that every new v2 Stage-1 ROOT branch survives offline and scoring."""

import argparse
import json
from pathlib import Path

import pyarrow.parquet as pq
import uproot


def root_columns(path):
    with uproot.open(path) as root:
        return set(root["events"].keys())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline-root", type=Path, required=True)
    ap.add_argument("--v2-root", type=Path, required=True)
    ap.add_argument("--audit", type=Path, required=True)
    ap.add_argument("--selected", type=Path, required=True)
    ap.add_argument("--scored", type=Path, required=True)
    ap.add_argument("--final-offline", type=Path)
    ap.add_argument("--final-bdt", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    added = root_columns(args.v2_root)-root_columns(args.baseline_root)
    if not added:
        raise ValueError("No new v2 ROOT branches found")
    files = {"audit": args.audit, "selected": args.selected, "scored": args.scored}
    if args.final_offline:
        files["final_offline"] = args.final_offline
    if args.final_bdt:
        files["final_bdt"] = args.final_bdt
    missing = {name: sorted(added-set(pq.read_schema(path).names))
               for name, path in files.items()}
    result = {"baseline_root": str(args.baseline_root),
              "v2_root": str(args.v2_root),
              "new_root_branches": len(added),
              "new_branch_names": sorted(added),
              "checked_tables": {name: str(path) for name, path in files.items()},
              "missing_by_table": missing,
              "all_new_branches_preserved": not any(missing.values())}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({key: result[key] for key in
                      ("new_root_branches", "missing_by_table",
                       "all_new_branches_preserved")}, indent=2))
    if not result["all_new_branches_preserved"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
