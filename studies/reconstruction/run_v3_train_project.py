#!/usr/bin/env python3
"""Finish a frozen v3 Zbb snapshot: prepare, train, project, and score."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, log):
    print("Running:", " ".join(str(item) for item in command), flush=True)
    with log.open("a") as output:
        subprocess.run([str(item) for item in command], stdout=output,
                       stderr=subprocess.STDOUT, check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--catalog", type=Path, required=True)
    ap.add_argument("--signal", type=Path, required=True)
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--snapshot", required=True)
    ap.add_argument("--full-branch-workers", type=int, default=4)
    args = ap.parse_args()
    root = args.run_dir
    catalog = root / "catalogs" / f"{args.snapshot}.json"
    catalog.parent.mkdir(parents=True, exist_ok=True)
    if catalog.exists() and digest(catalog) != digest(args.catalog):
        raise ValueError("Frozen snapshot catalog already has different contents")
    if not catalog.exists():
        shutil.copy2(args.catalog, catalog)
    prepared = root / "prepared"
    model = root / "models" / args.snapshot
    projection_dir = root / "projections" / args.snapshot
    final = root / "fixed_cut_tables" / args.snapshot
    model.parent.mkdir(exist_ok=True)
    projection_dir.parent.mkdir(exist_ok=True)
    final.parent.mkdir(exist_ok=True)
    python = sys.executable
    run([python, "studies/reconstruction/prepare_offline_bdt.py",
         "--signal", args.signal, "--zbb-catalog", catalog,
         "--config", "config/lb_offline_selections.json",
         "--stage1-config", "config/lb_reco_preselection_15mev_45_65_3d.json",
         "--scenario", "lambda12p5_lbE10p5_same_hemi_all",
         "--output-dir", prepared, "--resume"], root / "prepare_refresh.log")
    train_summary = model / "training_summary.json"
    if train_summary.exists():
        previous = json.loads(train_summary.read_text())
        if previous["prepared_manifest_sha256"] != digest(prepared / "summary.json"):
            raise ValueError("Existing model was trained on another preparation")
    else:
        run([python, "studies/reconstruction/train_offline_bdt.py",
             "--prepared-dir", prepared, "--output-dir", model,
             "--feature-config", "config/lb_bdt_features.json",
             "--feature-set", "v3_offline_no_veto_proposal"],
            root / f"train_{args.snapshot}.log")
    response = model / "response_checks"
    if not response.exists():
        run([python, "studies/reconstruction/inspect_v3_bdt_response.py",
             "--prepared-dir", prepared, "--model-dir", model,
             "--output-dir", response], root / f"inspect_{args.snapshot}.log")
    projection = projection_dir / "projection.json"
    if not projection.exists():
        run([python, "studies/reconstruction/project_offline_bdt.py",
             "--prepared-dir", prepared, "--model-dir", model,
             "--max-expected-background", "1000000", "--min-significance", "10",
             "--output-dir", projection_dir], root / f"project_{args.snapshot}.log")
    choice = json.loads(projection.read_text()).get("validation_choice")
    if choice and not (final / "manifest.json").exists():
        run([python, "studies/reconstruction/assemble_stage2_output.py",
             "--prepared-dir", prepared, "--scored-dir", model / "scored_selected",
             "--projection", projection, "--output-dir", final],
            root / f"assemble_{args.snapshot}.log")
    full = root / "full_branch" / args.snapshot
    command = [python, "studies/reconstruction/run_v3_full_branch.py",
               "--prepared-dir", prepared, "--model-dir", model,
               "--output-dir", full, "--workers", args.full_branch_workers]
    if choice:
        command += ["--projection", projection]
    run(command, root / f"full_branch_{args.snapshot}.log")
    print(json.dumps({"catalog": str(catalog), "prepared": str(prepared),
                      "model": str(model), "projection": str(projection),
                      "fixed_cut_available": bool(choice),
                      "full_branch": str(full / "full_stage2")}, indent=2))


if __name__ == "__main__":
    main()
