#!/usr/bin/env python3
"""Reapply a named offline selection to a frozen all-candidate audit.

This avoids reading Delphes/FCCAnalyses ROOT again when the offline cut alone
changes. Every candidate receives updated pass flags in a separate audit;
the parent audit and its processed-event denominators remain immutable.
"""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


def replace_column(table, name, values):
    index = table.schema.get_field_index(name)
    if index < 0:
        return table.append_column(name, pa.array(values))
    return table.set_column(index, name, pa.array(values))


def counts(frame, mask, sample):
    part = frame.loc[mask]
    item = {"candidates": len(part), "events": int(part.event_entry.nunique())}
    direct = part.truth_matched == 1
    if sample == "signal":
        item["direct_candidates"] = int(direct.sum())
        item["direct_events"] = int(part.loc[direct, "event_entry"].nunique())
        item["wrong_candidates"] = len(part) - item["direct_candidates"]
    else:
        item["direct_in_zbb_candidates"] = int(direct.sum())
        item["background_candidates"] = len(part) - int(direct.sum())
    return item


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parent-dir", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=Path("config/lb_offline_selections.json"))
    ap.add_argument("--scenario", required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    cfg = json.loads(args.config.read_text())
    scenario = cfg["scenarios"][args.scenario]
    parent = json.loads((args.parent_dir / "summary.json").read_text())
    parent_pair = parent.get("pair_definition", "all_raw_type22")
    requested_pair = scenario.get("partner_definition", "all_raw_type22")
    if parent_pair != requested_pair:
        raise ValueError(f"Parent audit stores {parent_pair} pair metrics, while "
                         f"{args.scenario} requires {requested_pair}; prepare "
                         "from stage-1 ROOT with the requested pair definition")
    if not 0 < scenario["lambda_half_window_mev"] <= 15:
        raise ValueError("Cannot recover a Lambda window wider than stage 1")
    if parent["fit_mass_range_gev"] != cfg["lb_mass_range_gev"]:
        raise ValueError("Fit range changed; first regenerate the parent audit")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    new_records = []
    for record in parent["records"]:
        sample = "signal" if record["source_id"] == -1 else "zbb"
        filename = f"{sample}_{record['source_id']}"
        table = pq.read_table(args.parent_dir / f"{filename}_audit.parquet")
        frame = table.to_pandas()
        fit = frame.pass_fit.to_numpy()
        window = np.isfinite(frame.lambda_mass.to_numpy()) & (
            abs(frame.lambda_mass.to_numpy()-cfg["lambda_reference_gev"]) <=
            scenario["lambda_half_window_mev"] / 1000.)
        lam = fit & window
        veto = scenario["veto"]
        veto_pass = {"none": np.ones(len(frame), bool),
                     "pi0": frame.pass_pi0.to_numpy(),
                     "pi0_eta": (frame.pass_pi0 & frame.pass_eta).to_numpy(),
                     "low_mass": frame.min_pair.to_numpy() >= scenario.get(
                         "diphoton_min_gev", cfg["low_diphoton_mass_max_gev"])}[veto]
        for cut in scenario.get("reco_cuts", []):
            if cut["column"] not in frame:
                raise ValueError(f"Unavailable reconstructed cut column: {cut['column']}")
            values = frame[cut["column"]].to_numpy()
            passed = np.isfinite(values) & (values > -998.)
            if "min" in cut:
                passed &= values >= cut["min"]
            if "max" in cut:
                passed &= values <= cut["max"]
            veto_pass &= passed
        selected = lam & veto_pass
        table = replace_column(table, "pass_lambda", lam)
        table = replace_column(table, "pass_selected", selected)
        pq.write_table(table, args.output_dir / f"{filename}_audit.parquet", compression="zstd")
        pq.write_table(table.filter(pa.array(selected)),
                       args.output_dir / f"{filename}_selected.parquet", compression="zstd")
        stages = {stage: counts(frame, mask, sample) for stage, mask in (
            ("stage1", np.ones(len(frame), bool)), ("fit", fit),
            ("lambda", lam), ("selected", selected))}
        multiplicity = Counter(frame.loc[selected].groupby("event_entry").size().tolist())
        new_record = {key: record[key] for key in ("path", "source_id", "root_output_events",
                                                    "read_output_events", "events_processed")}
        for key in ("preserved_optional_branches", "preserved_pair_list_branches"):
            if key in record:
                new_record[key] = record[key]
        new_record["stages"] = stages
        new_record["selected_event_multiplicity"] = dict(sorted(multiplicity.items()))
        new_records.append(new_record)
    result = {key: parent[key] for key in ("signal", "zbb_catalog", "zbb_chunk_ids",
                                            "events_processed", "fit_mass_range_gev",
                                            "stage1_config", "stage1_config_sha256",
                                            "fccanalyses_revision", "repository_revision")
              if key in parent}
    result.update({"parent_preparation": str(args.parent_dir / "summary.json"),
                   "parent_preparation_sha256": hashlib.sha256(
                       (args.parent_dir / "summary.json").read_bytes()).hexdigest(),
                   "config": str(args.config),
                   "config_sha256": hashlib.sha256(args.config.read_bytes()).hexdigest(),
                   "scenario": args.scenario, "scenario_definition": scenario,
                   "pair_definition": requested_pair,
                   "max_output_events_per_file": parent["max_output_events_per_file"],
                   "records": new_records})
    result["stage_counts"] = {}
    for sample in ("signal", "zbb"):
        own = [r for r in new_records if (r["source_id"] == -1) == (sample == "signal")]
        result["stage_counts"][sample] = {
            stage: dict(sum((Counter(r["stages"][stage]) for r in own), Counter()))
            for stage in ("stage1", "fit", "lambda", "selected")}
        baseline = result["stage_counts"][sample]["stage1"]
        previous = baseline
        for stage in ("stage1", "fit", "lambda", "selected"):
            item = result["stage_counts"][sample][stage]
            for unit in ("candidates", "events"):
                item[f"conditional_{unit}_retention"] = item[unit]/previous[unit] if previous[unit] else None
                item[f"cumulative_{unit}_retention"] = item[unit]/baseline[unit] if baseline[unit] else None
            denominator = result["events_processed"][sample]
            if denominator:
                item["event_efficiency_per_processed_event"] = item["events"]/denominator
                item["candidate_rate_per_processed_event"] = item["candidates"]/denominator
                if sample == "signal":
                    item["direct_candidate_rate_per_generated_event"] = item["direct_candidates"]/denominator
            previous = item
    (args.output_dir / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"scenario": args.scenario, "events_processed": result["events_processed"],
                      "selected": {sample: result["stage_counts"][sample]["selected"]
                                   for sample in ("signal", "zbb")}}, indent=2))


if __name__ == "__main__":
    main()
