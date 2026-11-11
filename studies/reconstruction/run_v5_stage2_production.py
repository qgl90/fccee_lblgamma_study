#!/usr/bin/env python3
"""Build one Stage-2 v5 ROOT ntuple from the full Stage-1 signal/Z inputs.

Each species is scored with the trained ROOT RBDT model, candidates are flagged
with the strict score > cut and training-consistent truth eligibility, and
events without an eligible passing candidate are dropped. Stage-1 branches are
all retained; candidate vectors remain aligned and ``v5_bdt_selected`` marks
the candidates that contribute to signal/background yields.
"""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import ROOT
import uproot


BASE = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs")
DEFAULT_INPUTS = {
    "signal": BASE / "stage1_v5_forced_modes_1m_20261006",
    "zbb": BASE / "zbb_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zbb_ecm91",
    "zcc": BASE / "zcc_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zcc_ecm91",
    "zss": BASE / "zss_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zss_ecm91",
}
SAMPLE_IDS = {"signal": 0, "zbb": 1, "zcc": 2, "zss": 3}


def input_files(sample, directory):
    if sample == "signal":
        return sorted(Path(directory).glob(
            "Lb2LambdaGammaPhysics_nev1000000_chunk*/chunk_0.root"))
    return sorted(Path(directory).glob("chunk_*.root"),
                  key=lambda p: int(p.stem.rsplit("_", 1)[-1]))


def counters(paths):
    processed = selected = entries = 0
    have_processed = have_selected = True
    for path in paths:
        with uproot.open(path) as root_file:
            p = getattr(root_file["eventsProcessed"], "value", None) \
                if "eventsProcessed" in root_file else None
            s = getattr(root_file["eventsSelected"], "value", None) \
                if "eventsSelected" in root_file else None
            have_processed &= p is not None
            have_selected &= s is not None
            if p is not None:
                processed += int(p)
            if s is not None:
                selected += int(s)
            entries += int(root_file["events"].num_entries)
    return {"eventsProcessed": processed if have_processed else None,
            "eventsSelected": selected if have_selected else None,
            "stage1_tree_entries": entries}


def expected_numerator(sample, cfg):
    br = cfg["branching_fractions"]
    nz = float(cfg["N_Z"])
    if sample == "signal":
        return (nz * br["Zbb"] * 2.0 * float(cfg["f_Lambdab_per_b"])
                * br["Lb_to_Lambda_gamma"] * br["Lambda_to_p_pi"])
    return nz * br[{"zbb": "Zbb", "zcc": "Zcc", "zss": "Zss"}[sample]]


def merge_root_files(inputs, output):
    merger = ROOT.TFileMerger(False, False)
    merger.OutputFile(str(output), "RECREATE")
    for path in inputs:
        if not merger.AddFile(str(path)):
            raise RuntimeError(f"Could not add {path} to Stage-2 merge")
    if not merger.Merge():
        raise RuntimeError(f"ROOT failed to merge Stage-2 files into {output}")


def write_summary(output, records):
    import numpy as np

    with uproot.update(output) as root_file:
        tree = root_file.mktree("stage2_sample_summary", {
            "sample_id": "int32", "eventsProcessed": "int64",
            "eventsSelected": "int64", "stage1_tree_entries": "int64",
            "stage1_efficiency": "float64", "stage1_candidates": "int64",
            "stage1_candidate_yield_per_generated_event": "float64",
            "combined_candidate_yield_per_generated_event": "float64",
            "bdt_selected_candidates": "int64", "stage2_bdt_efficiency": "float64",
            "candidate_expected_weight": "float64",
            "expected_candidates_before_bdt": "float64",
            "expected_candidates_after_bdt": "float64",
            "stage2_event_efficiency": "float64",
            "combined_event_efficiency": "float64",
        })
        tree.extend({
            "sample_id": np.asarray([r["sample_id"] for r in records], dtype=np.int32),
            "eventsProcessed": np.asarray([r["eventsProcessed"] for r in records], dtype=np.int64),
            "eventsSelected": np.asarray([r["eventsSelected"] for r in records], dtype=np.int64),
            "stage1_tree_entries": np.asarray([r["stage1_tree_entries"] for r in records], dtype=np.int64),
            "stage1_efficiency": np.asarray([r["stage1_efficiency"] for r in records]),
            "stage1_candidates": np.asarray([r["stage1_candidates"] for r in records], dtype=np.int64),
            "stage1_candidate_yield_per_generated_event": np.asarray([r["stage1_candidate_yield_per_generated_event"] for r in records]),
            "combined_candidate_yield_per_generated_event": np.asarray([r["combined_candidate_yield_per_generated_event"] for r in records]),
            "bdt_selected_candidates": np.asarray([r["bdt_selected_candidates"] for r in records], dtype=np.int64),
            "stage2_bdt_efficiency": np.asarray([r["stage2_bdt_efficiency"] for r in records]),
            "candidate_expected_weight": np.asarray([r["candidate_expected_weight"] for r in records]),
            "expected_candidates_before_bdt": np.asarray([r["expected_candidates_before_bdt"] for r in records]),
            "expected_candidates_after_bdt": np.asarray([r["expected_candidates_after_bdt"] for r in records]),
            "stage2_event_efficiency": np.asarray([r["stage2_event_efficiency"] for r in records]),
            "combined_event_efficiency": np.asarray([r["combined_event_efficiency"] for r in records]),
        })


def main():
    repo = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=Path("/tmp/rquaglia/stage2_v5_bdt_20261007"))
    parser.add_argument("--model", type=Path,
                        default=Path("/tmp/rquaglia/v5_bdt_all_20261007/model_complete/v5_weighted_bdt_rbdt.root"))
    parser.add_argument("--features-json", type=Path,
                        default=repo / "studies/reconstruction/v5_bdt_feature_schema.json.in")
    parser.add_argument("--config", type=Path,
                        default=repo / "config/stage1_v5_weighted_comparison.json")
    parser.add_argument("--bdt-cut", type=float, default=0.4)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--dry-run", action="store_true")
    for sample in SAMPLE_IDS:
        parser.add_argument(f"--{sample}-dir", type=Path, default=DEFAULT_INPUTS[sample])
    args = parser.parse_args()
    if not 0 <= args.bdt_cut <= 1:
        parser.error("--bdt-cut must be in [0,1]")
    if not args.model.is_file():
        parser.error(f"RBDT model not found: {args.model}")
    if not args.features_json.is_file():
        parser.error(f"Feature schema not found: {args.features_json}")
    config = json.loads(args.config.read_text())
    directories = {sample: getattr(args, f"{sample}_dir") for sample in SAMPLE_IDS}
    files = {sample: input_files(sample, directories[sample]) for sample in SAMPLE_IDS}
    for sample, paths in files.items():
        if not paths:
            parser.error(f"No Stage-1 inputs found for {sample} in {directories[sample]}")
        missing = [str(p) for p in paths if not p.is_file()]
        if missing:
            parser.error(f"Missing {sample} inputs, first: {missing[0]}")
    print(json.dumps({s: {"directory": str(directories[s]), "files": len(files[s]),
                         "first": str(files[s][0]), "last": str(files[s][-1])}
                      for s in SAMPLE_IDS}, indent=2), flush=True)
    if args.dry_run:
        return
    if args.output_dir.exists() and any(args.output_dir.iterdir()):
        parser.error(f"Refusing to overwrite non-empty output directory {args.output_dir}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = args.output_dir / "by_sample"
    tmp_dir.mkdir()
    helper = repo / "studies/reconstruction/apply_v5_rbdt_stage2.py"
    records = []
    sidecars = []
    for sample, sample_id in SAMPLE_IDS.items():
        source = counters(files[sample])
        processed = source["eventsProcessed"]
        selected = source["eventsSelected"]
        if not processed or selected is None:
            raise RuntimeError(f"Missing eventsProcessed/eventsSelected counters for {sample}")
        numerator = expected_numerator(sample, config)
        weight = numerator / processed
        stage1_eff = selected / processed
        output = tmp_dir / f"{sample}.root"
        command = [sys.executable, str(helper), "--input",
                   *[str(p) for p in files[sample]], "--model", str(args.model),
                   "--features-json", str(args.features_json), "--output", str(output),
                   "--threads", str(args.threads), "--score-cut", str(args.bdt_cut),
                   "--filter-events-with-passing-candidate", "--sample-id", str(sample_id),
                   "--candidate-weight", repr(weight), "--stage1-efficiency", repr(stage1_eff),
                   "--add-analysis-selection", "--skip-source-counters"]
        if sample == "signal":
            command.append("--signal-truth-only")
        print(f"[stage2] scoring {sample}: {len(files[sample])} chunks", flush=True)
        subprocess.run(command, check=True, cwd=repo)
        sidecar = json.loads(output.with_suffix(".root.stage2.json").read_text())
        counts = sidecar["analysis_candidate_counts"]
        total_events = int(source["stage1_tree_entries"])
        selected_events = int(sidecar["input_events_written"])
        candidate_eff = float(counts["candidate_efficiency"])
        passed = int(counts["bdt_selected_candidates"])
        candidates = int(counts["eligible_candidates"])
        records.append({
            "sample": sample, "sample_id": sample_id,
            "eventsProcessed": int(processed),
            "eventsSelected": int(selected or 0),
            "stage1_tree_entries": total_events,
            "stage1_efficiency": stage1_eff,
            "stage1_candidates": candidates,
            "stage1_candidate_yield_per_generated_event": candidates / processed,
            "combined_candidate_yield_per_generated_event": passed / processed,
            "bdt_selected_candidates": passed,
            "stage2_bdt_efficiency": candidate_eff,
            "candidate_expected_weight": weight,
            "expected_candidates_before_bdt": candidates * weight,
            "expected_candidates_after_bdt": passed * weight,
            "stage2_event_efficiency": selected_events / total_events if total_events else 0.,
            "combined_event_efficiency": stage1_eff * selected_events / total_events if total_events else 0.,
            "stage2_events_written": selected_events,
            "input_files": len(files[sample]),
            "input_directory": str(directories[sample]),
            "model": str(args.model),
        })
        sidecars.append(output)
    final = args.output_dir / "stage2_v5_bdt.root"
    merge_root_files(sidecars, final)
    write_summary(final, records)
    shutil.rmtree(tmp_dir)
    manifest = {
        "stage": "Stage 2 v5 BDT selection",
        "output": str(final), "tree": "events",
        "summary_tree": "stage2_sample_summary",
        "bdt_cut": args.bdt_cut, "operator": ">",
        "model": str(args.model), "features_json": str(args.features_json),
        "sample_id_map": {str(v): k for k, v in SAMPLE_IDS.items()},
        "candidate_semantics": {
            "signal": "lb_truth_matched == 1",
            "zbb_zcc_zss": "lb_truth_matched != 1",
            "candidate_filter": "v5_bdt_score > bdt_cut",
            "retained_event": "at least one eligible candidate passes; all original Stage-1 event columns and candidate vectors are retained",
            "use_for_candidate_yields": "select v5_bdt_selected == 1; multiply each selected candidate by v5_expected_candidate_weight",
        },
        "weighting": "N_Z times the configured branching fractions divided by summed Stage-1 eventsProcessed; the candidate count already reflects Stage-1 selection, so do not multiply Stage-1 efficiency a second time",
        "samples": records,
    }
    (args.output_dir / "stage2_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"output": str(final), "manifest": str(args.output_dir / "stage2_manifest.json"),
                      "samples": [{k: r[k] for k in ("sample", "input_files", "stage1_candidates",
                                                       "bdt_selected_candidates", "stage2_bdt_efficiency",
                                                       "expected_candidates_after_bdt")}
                                  for r in records]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
