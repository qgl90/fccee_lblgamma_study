#!/usr/bin/env python3
"""Create a one-file RDataFrame Snapshot with the v5 candidate features."""
import argparse
from pathlib import Path
import sys

import ROOT

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_v5_bdt_features as audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=("zbb", "zcc", "zss", "signal"), required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    ROOT.gROOT.SetBatch(True)
    ROOT.EnableImplicitMT(args.workers)
    audit.rdf_cpp_setup(ROOT)
    input_file = ROOT.TFile.Open(str(args.input), "READ")
    if not input_file or input_file.IsZombie():
        raise RuntimeError(f"ROOT could not open {args.input}")
    tree = input_file.Get("events")
    if not tree:
        raise RuntimeError(f"No events tree in {args.input}")

    matched = args.sample == "signal"
    frame = ROOT.RDataFrame(tree).Filter("lb_mass.size() > 0")
    index_name = "v5_candidate_indices"
    frame = frame.Define(index_name,
                         f"v5Audit::indices(lb_truth_matched, {'true' if matched else 'false'})")
    frame = frame.Define("v5_event_entry", "rdfentry_")
    feature_columns = []
    for index, feature in enumerate(audit.FEATURES):
        column = f"v5_feature_{index}"
        frame = frame.Define(column, audit.rdf_feature_expression(feature, matched))
        feature_columns.append(column)

    args.snapshot.parent.mkdir(parents=True, exist_ok=True)
    options = ROOT.RDF.RSnapshotOptions()
    options.fMode = "RECREATE"
    frame.Snapshot("events", str(args.snapshot),
                   [index_name, "v5_event_entry", *feature_columns], options)
    input_file.Close()
    print(f"Snapshot written: {args.snapshot}", flush=True)


if __name__ == "__main__":
    main()
