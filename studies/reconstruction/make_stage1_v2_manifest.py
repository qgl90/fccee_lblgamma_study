#!/usr/bin/env python3
"""Record the completed direct-sample v2 reconstruction and comparisons."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess


REPO = Path(__file__).resolve().parents[2]
EOS = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs")
COMPARISONS = EOS / "offline_bdt_session_20261001/stage1_v2_full_comparison"
RECO_CONFIG = REPO / "config/lb_reco_preselection_15mev_45_65_3d.json"
OBS_CONFIG = REPO / "config/lb_observables.json"
SAMPLES = {
    "signal_physics": ("Lb2LambdaGammaPhysics_nev100000_IDEA_edm4hep.root",
                       "nominal_preselection_100k_signal_physics_reco.root",
                       "physics"),
    "signal_phsp": ("Lb2LambdaGamma_nev100000_IDEA_edm4hep.root",
                    "nominal_preselection_100k_signal_phsp_reco.root",
                    "phsp"),
    "lbgamma_eta": ("Lb2LambdaEta_nev100000_IDEA_edm4hep.root",
                    "nominal_preselection_100k_lbgamma_eta_reco.root",
                    "eta"),
}


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b""):
            result.update(block)
    return result.hexdigest()


def revision(path):
    return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"],
                                   text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    manifest = {
        "name": "direct_stage1_3d_activity_v2",
        "status": "completed_and_compared",
        "generated_events_per_sample": 100000,
        "reconstruction_script": "analysis/studies/lb2lambda_gamma_reco.py",
        "reconstruction_config": str(RECO_CONFIG),
        "reconstruction_config_sha256": digest(RECO_CONFIG),
        "observable_config": str(OBS_CONFIG),
        "observable_config_sha256": digest(OBS_CONFIG),
        "fccanalyses_revision": revision(REPO / "external/FCCAnalyses"),
        "repository_head_with_local_edits": revision(REPO),
        "comparison_script_sha256": digest(
            REPO / "studies/reconstruction/compare_stage1_v2.py"),
        "validation_script_sha256": digest(
            REPO / "studies/reconstruction/verify_stage1_v2_outputs.py"),
        "flatten_script_sha256": digest(
            REPO / "studies/reconstruction/flatten_candidates.py"),
        "source_sha256": {str(path.relative_to(REPO)): digest(path) for path in (
            REPO / "analysis/studies/lb_candidate_builder.h",
            REPO / "analysis/studies/lb_candidate_observables.h",
            REPO / "analysis/studies/lb2lambda_gamma_reco.py",
            REPO / "analysis/studies/observables_stage1.py",
        )},
        "samples": {},
        "zbb": "PI will run the distinct Condor v2 campaign; no new Zbb tuple here",
    }
    for name, (input_name, old_name, report_name) in SAMPLES.items():
        input_path = EOS / input_name
        old_path = EOS / old_name
        new_path = EOS / old_name.replace(".root", "_v2.root")
        candidate_path = EOS / old_name.replace("_reco.root", "_candidates_v2.parquet")
        comparison_path = COMPARISONS / f"lblgamma_stage1_v2_compare_{report_name}.json"
        validation_path = COMPARISONS / f"lblgamma_stage1_v2_verify_{name}.json"
        comparison = json.loads(comparison_path.read_text())
        validation = json.loads(validation_path.read_text())
        manifest["samples"][name] = {
            "input": str(input_path), "input_sha256": digest(input_path),
            "old_stage1": str(old_path), "old_stage1_sha256": digest(old_path),
            "stage1_v2": str(new_path), "stage1_v2_sha256": digest(new_path),
            "candidates_v2": str(candidate_path),
            "candidates_v2_sha256": digest(candidate_path),
            "comparison": str(comparison_path),
            "comparison_plot": str(comparison_path.with_suffix(".png")),
            "validation": str(validation_path),
            "processing_command": (
                "LB_RECO_CONFIG=$PWD/config/lb_reco_preselection_15mev_45_65_3d.json "
                "fccanalysis run analysis/studies/lb2lambda_gamma_reco.py "
                f"--files-list {input_path} --output {new_path} --ncpus 4"),
            "candidate_bearing_events": validation["candidate_bearing_events"],
            "candidate_rows": validation["candidate_rows"],
            "direct_truth_matched_candidates": validation["truth_matched_candidates"],
            "old_only_candidates": comparison["old_only_candidates"],
            "v2_only_candidates": comparison["new_only_candidates"],
            "shared_labels_match": comparison["all_shared_labels_match"],
            "event_entry_changed_for_common_events":
                comparison["common_events_with_changed_event_entry"],
        }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(manifest, indent=2)+"\n")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
