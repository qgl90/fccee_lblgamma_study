#!/usr/bin/env python3
"""Attach MC ancestry to every fixed-BDT Zbb candidate for diagnostics.

The scored selection is reconstructed-only. Truth is read afterward from the
matching native ROOT event and candidate slot; it never changes the cut.
"""

import argparse
from collections import Counter
import json
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import uproot


BRANCHES = ("event_entry", "lb_proton_index", "lb_pion_index", "lb_photon_index",
            "lb_lambda_slot", "lb_truth_matched", "lambda_truth_matched",
            "reco_mc_index", "reco_mc_pdg", "reco_mc_parent_index",
            "reco_mc_parent_pdg", "reco_mc_grandparent_index",
            "reco_mc_grandparent_pdg")
LEG_FIELDS = ("mc_index", "mc_pdg", "mc_parent_index", "mc_parent_pdg",
              "mc_grandparent_index", "mc_grandparent_pdg")
TREE_FIELDS = {field: "reco_" + field for field in LEG_FIELDS}


def photon_origin(row):
    pdg = abs(row["photon_mc_pdg"])
    mother = abs(row["photon_mc_parent_pdg"])
    grandmother = abs(row["photon_mc_grandparent_pdg"])
    if row["photon_mc_index"] < 0:
        return "No unique MC match"
    if pdg != 22:
        return "Matched non-photon"
    if mother == 111:
        return "Photon from pi0"
    if mother == 221:
        return "Photon from eta"
    if mother == 5122:
        return "Photon directly from Lambda_b"
    if grandmother == 5122:
        return "Photon from Lambda_b descendant"
    if mother == 0:
        return "Photon with no recorded mother"
    return "Other matched photon"


def lambda_origin(row):
    if row["lambda_truth_matched"] == 1:
        return "True Lambda daughters"
    if abs(row["proton_mc_pdg"]) == 2212 and abs(row["pion_mc_pdg"]) == 211:
        return "Correct daughter IDs, other pair"
    return "Wrong or unmatched daughter ID"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--projection-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    prepared = json.loads((args.prepared_dir / "summary.json").read_text())
    projection = json.loads((args.projection_dir / "projection.json").read_text())
    cut = projection["validation_choice"]["score"]
    rows = []
    columns = ["source_id", "event_entry", "candidate_slot", "lb_mass",
               "bdt_score", "truth_matched", "pass_eta", "min_pair"]
    records = prepared["records"][1:]
    for file_number, record in enumerate(records, 1):
        source_id = record["source_id"]
        path = args.model_dir / "scored_selected" / f"zbb_{source_id}_selected.parquet"
        if not path.exists():
            continue
        frame = pq.read_table(path, columns=columns).to_pandas()
        frame = frame.loc[frame.bdt_score >= cut]
        if frame.empty:
            continue
        with uproot.open(record["path"]) as root:
            tree = root["events"]
            entry = tree["event_entry"].array(library="np")
            wanted = frame.event_entry.to_numpy(dtype=np.int64)
            loc = np.searchsorted(entry, wanted) if np.all(np.diff(entry) >= 0) else None
            if loc is None or np.any(loc >= len(entry)) or np.any(entry[loc] != wanted):
                positions = {int(value): i for i, value in enumerate(entry)}
                loc = np.asarray([positions[int(value)] for value in wanted], dtype=np.int64)
            start, stop = int(loc.min()), int(loc.max()) + 1
            block = tree.arrays(BRANCHES, entry_start=start, entry_stop=stop,
                                library="ak", how=dict)
        for (_, item), position in zip(frame.iterrows(), loc):
            i = int(position - start)
            slot = int(item.candidate_slot)
            lambda_slot = int(block["lb_lambda_slot"][i][slot])
            row = {"source_id": source_id, "event_entry": int(item.event_entry),
                   "candidate_slot": slot, "lb_mass": float(item.lb_mass),
                   "bdt_score": float(item.bdt_score),
                   "truth_matched": int(item.truth_matched),
                   "pass_eta": bool(item.pass_eta),
                   "pass_min_gg_1": bool(item.min_pair >= 1),
                   "min_pair": float(item.min_pair),
                   "lambda_truth_matched": int(block["lambda_truth_matched"][i][lambda_slot]),
                   "root_path": record["path"]}
            actual_truth = int(block["lb_truth_matched"][i][slot])
            if actual_truth != row["truth_matched"]:
                raise ValueError(f"Truth label mismatch: {source_id}/{item.event_entry}/{slot}")
            for leg in ("proton", "pion", "photon"):
                reco_index = int(block[f"lb_{leg}_index"][i][slot])
                row[f"{leg}_reco_index"] = reco_index
                for field, branch in TREE_FIELDS.items():
                    row[f"{leg}_{field}"] = int(block[branch][i][reco_index])
            row["photon_origin"] = photon_origin(row)
            row["lambda_origin"] = lambda_origin(row)
            row["combined_category"] = ("Fully matched Lambda_b -> Lambda gamma"
                 if row["truth_matched"] == 1 else
                 row["lambda_origin"] + " + " + row["photon_origin"])
            rows.append(row)
        if file_number % 100 == 0:
            print(f"Read {file_number}/{len(records)} Zbb ROOT chunks", flush=True)
    table = pd.DataFrame(rows).sort_values(["source_id", "event_entry", "candidate_slot"])
    args.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_parquet(args.output_dir / "post_bdt_zbb_truth_rows.parquet", index=False)
    table.to_csv(args.output_dir / "post_bdt_zbb_truth_rows.csv", index=False)
    nonmatched = table.loc[table.truth_matched != 1]
    direct = table.loc[table.truth_matched == 1]
    expected_other = projection["independent_test"]["zbb"]["candidates"]
    if len(nonmatched) == 0 or len(direct) == 0 or expected_other <= 0:
        raise ValueError("Unexpected empty post-BDT category")
    summary = {"fixed_score": cut,
               "input_processed_zbb_events": prepared["events_processed"]["zbb"],
               "all_post_bdt_candidates": len(table),
               "direct_truth_matched": len(direct),
               "nonmatched_background": len(nonmatched),
               "nonmatched_after_eta": int(nonmatched.pass_eta.sum()),
               "direct_after_eta": int(direct.pass_eta.sum()),
               "nonmatched_after_min_gg_1": int(nonmatched.pass_min_gg_1.sum()),
               "direct_after_min_gg_1": int(direct.pass_min_gg_1.sum()),
               "photon_origin_nonmatched": nonmatched.photon_origin.value_counts().to_dict(),
               "lambda_origin_nonmatched": nonmatched.lambda_origin.value_counts().to_dict(),
               "combined_category_nonmatched": nonmatched.combined_category.value_counts().to_dict(),
               "photon_origin_nonmatched_after_eta": nonmatched.loc[
                   nonmatched.pass_eta, "photon_origin"].value_counts().to_dict(),
               "photon_from_pi0": int((nonmatched.photon_mc_parent_pdg.abs() == 111).sum()),
               "photon_from_eta": int((nonmatched.photon_mc_parent_pdg.abs() == 221).sum()),
               "photon_direct_from_Lambda_b": int((nonmatched.photon_mc_parent_pdg.abs() == 5122).sum()),
               "photon_pi0_or_eta_with_Lambda_b_grandmother": int((
                   nonmatched.photon_mc_parent_pdg.abs().isin([111,221]) &
                   (nonmatched.photon_mc_grandparent_pdg.abs() == 5122)).sum()),
               "candidate_rows": str(args.output_dir / "post_bdt_zbb_truth_rows.parquet")}
    for leg in ("proton", "pion", "photon"):
        for scope, subset in (("nonmatched", nonmatched),
                              ("nonmatched_after_eta", nonmatched.loc[nonmatched.pass_eta])):
            triples = subset[[f"{leg}_mc_pdg", f"{leg}_mc_parent_pdg",
                              f"{leg}_mc_grandparent_pdg"]].value_counts().head(20)
            summary[f"{leg}_top_truth_triples_{scope}"] = [
                {"true_id": int(ids[0]), "mother_true_id": int(ids[1]),
                 "grandmother_true_id": int(ids[2]), "candidates": int(count)}
                for ids, count in triples.items()]
    (args.output_dir / "post_bdt_zbb_truth_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    for ax, column, title in ((axes[0], "photon_origin", "Candidate-photon MC origin"),
                              (axes[1], "lambda_origin", "pion/proton pair origin")):
        values = nonmatched[column].value_counts().sort_values()
        ax.barh(values.index, values.values, color="#c44e52")
        ax.set(xlabel="Post-BDT nonmatched Zbb candidates", title=title)
        ax.grid(axis="x", alpha=.2)
    fig.suptitle(f"Zbb ancestry after π⁰ selection and BDT ≥ {cut:.5f} | "
                 f"{len(nonmatched)} nonmatched + {len(direct)} direct matched",
                 fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, .92))
    fig.savefig(args.output_dir / "zbb_truth_categories.png", dpi=180)
    plt.close(fig)
    print(json.dumps({key: summary[key] for key in (
        "all_post_bdt_candidates", "direct_truth_matched", "nonmatched_background",
        "nonmatched_after_eta", "photon_origin_nonmatched",
        "lambda_origin_nonmatched", "photon_from_pi0", "photon_from_eta",
        "photon_direct_from_Lambda_b")}, indent=2))


if __name__ == "__main__":
    main()
