#!/usr/bin/env python3
"""Validate the shared detector, software and central EDM4hep sample contract."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "central_configuration.json"


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_json(path):
    return json.loads(path.read_text())


def schema_hash(tree):
    branches = sorted((k, str(v.typename)) for k, v in tree.items()
                      if not k.startswith("podio_metadata"))
    digest = hashlib.sha256(json.dumps(branches).encode()).hexdigest()[:16]
    return len(branches), digest


def check_detector_registry(cfg, errors, check_stacks=False):
    """Validate the card, stack and named detector-scenario registry."""
    generation = cfg.get("software", {}).get("generation", {})
    stacks = generation.get("stacks", {})
    cards = cfg.get("detector_cards", {})
    scenarios = cfg.get("generation_scenarios", {})
    output_cards = cfg.get("output_cards", {})
    if not isinstance(stacks, dict) or not stacks:
        errors.append("missing software.generation.stacks registry")
    if not isinstance(cards, dict) or not cards:
        errors.append("missing detector_cards registry")
        return
    if not isinstance(scenarios, dict) or not scenarios:
        errors.append("missing generation_scenarios registry")

    cards_by_path = {}
    for key, card in cards.items():
        rel = card.get("path")
        if not rel:
            errors.append(f"detector_cards.{key}: missing path")
            continue
        path = ROOT / rel
        if not path.is_file():
            errors.append(f"detector_cards.{key}: missing card {rel}")
            continue
        if sha256(path) != card.get("sha256"):
            errors.append(f"detector_cards.{key}: sha256 mismatch for {rel}")
        if rel in cards_by_path:
            errors.append(f"detector_cards.{key}: duplicate path {rel} (also {cards_by_path[rel][0]})")
        cards_by_path[rel] = (key, card)
        required = card.get("required_stack")
        if required is not None and required not in stacks:
            errors.append(f"detector_cards.{key}: unknown required_stack {required!r}")

    output_by_path = {}
    for key, out in output_cards.items():
        rel = out.get("path")
        path = ROOT / rel if rel else None
        if not rel or not path.is_file():
            errors.append(f"output_cards.{key}: missing path {rel!r}")
            continue
        if sha256(path) != out.get("sha256"):
            errors.append(f"output_cards.{key}: sha256 mismatch for {rel}")
        output_by_path[rel] = (key, out)

    reference_scenario = generation.get("reference_scenario")
    if reference_scenario not in scenarios:
        errors.append(f"generation.reference_scenario missing from generation_scenarios: {reference_scenario!r}")

    seen_tags = {}
    for name, scenario in scenarios.items():
        stack_name = scenario.get("stack")
        stack = stacks.get(stack_name)
        if stack is None:
            errors.append(f"generation_scenarios.{name}: unknown stack {stack_name!r}")
        card_rel = scenario.get("delphes_card")
        card_info = cards_by_path.get(card_rel)
        if card_info is None:
            errors.append(f"generation_scenarios.{name}: card not registered: {card_rel!r}")
        else:
            card_key, card = card_info
            if scenario.get("card_key") != card_key:
                errors.append(f"generation_scenarios.{name}: card_key {scenario.get('card_key')!r} != {card_key!r}")
            if card.get("runnable") is False:
                errors.append(f"generation_scenarios.{name}: uses non-runnable source card {card_rel}")
            if card.get("required_stack") and card["required_stack"] != stack_name:
                errors.append(f"generation_scenarios.{name}: card requires stack {card['required_stack']!r}, got {stack_name!r}")
            if stack is not None:
                syntax = stack.get("card_syntax")
                if syntax == "namespace_tcl" and card.get("syntax") != "namespace_tcl":
                    errors.append(f"generation_scenarios.{name}: stack requires namespace_tcl card, got {card.get('syntax')}")
                if syntax == "legacy_tcl" and card.get("syntax") != "legacy_tcl":
                    errors.append(f"generation_scenarios.{name}: reference stack requires legacy_tcl card, got {card.get('syntax')}")
        edm_rel = scenario.get("edm4hep_card")
        if edm_rel not in output_by_path:
            errors.append(f"generation_scenarios.{name}: unregistered edm4hep_card {edm_rel!r}")
        tag = str(scenario.get("output_tag", ""))
        if not tag or any(ch not in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-" for ch in tag):
            errors.append(f"generation_scenarios.{name}: invalid output_tag {tag!r}")
        elif tag in seen_tags:
            errors.append(f"generation_scenarios.{name}: output_tag {tag!r} also used by {seen_tags[tag]}")
        else:
            seen_tags[tag] = name
        fdir = scenario.get("fccanalyses_dir")
        if fdir:
            fpath = Path(os.path.expandvars(fdir))
            if not fpath.is_absolute():
                fpath = ROOT / fpath
            if check_stacks and not fpath.is_dir():
                errors.append(f"generation_scenarios.{name}: missing FCCAnalyses dir {fpath}")
        if not isinstance(scenario.get("compatible_with_central_samples"), bool):
            errors.append(f"generation_scenarios.{name}: compatible_with_central_samples must be boolean")

    if reference_scenario in scenarios:
        ref = scenarios[reference_scenario]
        ref_card = cfg.get("calorimeter_designs", {}).get("reference_card", {}).get("path")
        if ref.get("delphes_card") != ref_card:
            errors.append(f"reference scenario card {ref.get('delphes_card')!r} != calorimeter reference {ref_card!r}")
        ref_stack = stacks.get(ref.get("stack"), {})
        if ref_stack.get("setup") != generation.get("stack_setup"):
            errors.append("reference scenario stack setup != software.generation.stack_setup")
        if not ref.get("compatible_with_central_samples"):
            errors.append("reference scenario must be compatible_with_central_samples")

    if check_stacks:
        for name, stack in stacks.items():
            setup = stack.get("setup")
            if not setup or not Path(setup).is_file():
                errors.append(f"stack.{name}: setup script not found: {setup!r}")
        field_aware = cfg.get("software", {}).get("fccanalyses", {}).get("field_aware", {})
        if field_aware:
            path = Path(field_aware.get("checkout", ""))
            if not path.is_dir():
                errors.append(f"field-aware FCCAnalyses checkout missing: {path}")
            elif field_aware.get("commit"):
                revision_file = path / field_aware.get("revision_file", "UPSTREAM_REVISION")
                if revision_file.is_file():
                    commit = revision_file.read_text().strip()
                elif (path / ".git").exists():
                    try:
                        commit = subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
                    except subprocess.CalledProcessError as exc:
                        errors.append(f"cannot inspect field-aware FCCAnalyses: {exc}")
                        commit = None
                else:
                    errors.append(f"field-aware FCCAnalyses has neither {revision_file.name} nor .git: {path}")
                    commit = None
                if commit is not None and commit != field_aware["commit"]:
                    errors.append(f"field-aware FCCAnalyses commit mismatch: {commit}")

    details = cfg.get("production_inventory", {}).get("details")
    if details and not (ROOT / details).is_file():
        errors.append(f"missing production inventory details: {details}")


def check_calo_production_recipes(cfg, errors):
    """Validate the simulated-scenario and emulated-design launch matrix."""
    recipes = cfg.get("calo_production_recipes")
    if not isinstance(recipes, dict):
        errors.append("missing calo_production_recipes registry")
        return
    canonical = cfg.get("calorimeter_designs", {}).get("canonical")
    whole_event = cfg.get("calorimeter_designs", {}).get("whole_event", {}).get("table")
    common = recipes.get("common", {})
    table_rel = common.get("emulated_design_table")
    if table_rel != canonical:
        errors.append(f"calo_production_recipes.common.emulated_design_table {table_rel!r} != {canonical!r}")
    table_path = ROOT / table_rel if table_rel else None
    table_names = []
    if table_path is None or not table_path.is_file():
        errors.append(f"calo_production_recipes: missing emulated design table {table_rel!r}")
    else:
        table_names = [d.get("name") for d in load_json(table_path).get("designs", [])]
    listed_designs = common.get("emulated_designs", [])
    if len(listed_designs) != len(set(listed_designs)) or set(listed_designs) != set(table_names):
        errors.append("calo_production_recipes.common.emulated_designs mismatch with canonical table: "
                      f"unlisted={sorted(set(table_names) - set(listed_designs))} "
                      f"missing={sorted(set(listed_designs) - set(table_names))}")
    scenarios = cfg.get("generation_scenarios", {})
    groups = ("simulated_production_scenarios", "simulated_probe_scenarios")
    known_scenarios = set()
    for group in groups:
        names = common.get(group, [])
        if not names:
            errors.append(f"calo_production_recipes.common.{group}: empty")
        if len(names) != len(set(names)):
            errors.append(f"calo_production_recipes.common.{group}: duplicate scenario")
        for name in names:
            if name not in scenarios:
                errors.append(f"calo_production_recipes.common.{group}: unknown scenario {name!r}")
            known_scenarios.add(name)
    extra_scenarios = set(scenarios) - known_scenarios
    if extra_scenarios:
        errors.append(f"generation_scenarios not classified in production recipes: {sorted(extra_scenarios)}")

    modes = recipes.get("modes")
    if not isinstance(modes, dict) or not modes:
        errors.append("calo_production_recipes.modes: empty")
        return
    for mode, recipe in modes.items():
        signals = recipe.get("signals", [])
        if not signals:
            errors.append(f"calo_production_recipes.modes.{mode}: no signals")
        for sig in signals:
            decay_rel = sig.get("decay_file")
            if not decay_rel or not (ROOT / decay_rel).is_file():
                errors.append(f"calo_production_recipes.modes.{mode}: missing decay_file {decay_rel!r}")
            if not isinstance(sig.get("parent_pdg"), int):
                errors.append(f"calo_production_recipes.modes.{mode}: invalid parent_pdg {sig.get('parent_pdg')!r}")
        simulated = recipe.get("simulated_scenarios", {})
        if not isinstance(simulated, dict):
            errors.append(f"calo_production_recipes.modes.{mode}: simulated_scenarios must be an object")
        else:
            for name in simulated:
                if name not in known_scenarios:
                    errors.append(f"calo_production_recipes.modes.{mode}: unknown simulated scenario {name!r}")
            for name in common.get("simulated_production_scenarios", []):
                if name not in simulated:
                    errors.append(f"calo_production_recipes.modes.{mode}: missing production scenario {name!r}")
        emulation = recipe.get("emulation", {})
        table = emulation.get("design_table")
        if table not in (canonical, whole_event):
            errors.append(f"calo_production_recipes.modes.{mode}: emulation.design_table must be {canonical!r} or {whole_event!r}")
        reco_configs = emulation.get("reco_configs", {})
        if not isinstance(reco_configs, dict):
            errors.append(f"calo_production_recipes.modes.{mode}: emulation.reco_configs must be an object")
            reco_configs = {}
        blocked = str(emulation.get("status", "")).startswith("blocked")
        if not blocked and not reco_configs:
            errors.append(f"calo_production_recipes.modes.{mode}: active emulation has no reco_configs")
        for label, rel in reco_configs.items():
            path = ROOT / rel
            if not path.is_file():
                errors.append(f"calo_production_recipes.modes.{mode}.{label}: missing reco config {rel}")
            elif table == canonical and load_json(path).get("calo_designs") != canonical:
                errors.append(f"calo_production_recipes.modes.{mode}.{label}: calo_designs != {canonical}")
            elif table == whole_event and "calo_designs" in load_json(path):
                errors.append(f"calo_production_recipes.modes.{mode}.{label}: per-candidate table in a whole-event config")
        for rel in emulation.get("stage1_configs", []):
            if not (ROOT / rel).is_file():
                errors.append(f"calo_production_recipes.modes.{mode}: missing Stage-1 config {rel}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-eos", action="store_true",
                        help="also inspect the first file and file count of each central sample")
    parser.add_argument("--check-stacks", action="store_true",
                        help="also verify installed generation stacks and the field-aware FCCAnalyses copy")
    args = parser.parse_args()
    cfg = load_json(CONFIG)
    errors = []
    check_detector_registry(cfg, errors, check_stacks=args.check_stacks)
    check_calo_production_recipes(cfg, errors)

    designs_cfg = cfg["calorimeter_designs"]
    canonical_rel = designs_cfg["canonical"]
    canonical_path = ROOT / canonical_rel
    if not canonical_path.is_file():
        errors.append(f"missing canonical design table: {canonical_rel}")
    else:
        if sha256(canonical_path) != designs_cfg["sha256"]:
            errors.append(f"canonical design table hash mismatch: {canonical_rel}")
        table = load_json(canonical_path)
        if table.get("version") != designs_cfg["version"]:
            errors.append(f"design table version mismatch: {table.get('version')!r}")
        names = [d.get("name") for d in table.get("designs", [])]
        if designs_cfg["reference_name"] not in names:
            errors.append(f"reference design not in table: {designs_cfg['reference_name']}")

    listed = set(designs_cfg["current_v3_reco_configs"])
    found = {str(p.relative_to(ROOT)) for p in (ROOT / "config").glob("*reco_v5*calo*v3*.json")}
    if listed != found:
        errors.append(f"v3 reco config list mismatch: unlisted={sorted(found - listed)} missing={sorted(listed - found)}")
    for rel in sorted(listed):
        path = ROOT / rel
        if not path.is_file():
            errors.append(f"missing v3 reco config: {rel}")
            continue
        value = load_json(path).get("calo_designs")
        if value != canonical_rel:
            errors.append(f"{rel}: calo_designs must reference {canonical_rel} by path, got {value!r}")

    whole = designs_cfg["whole_event"]
    table_path = ROOT / whole["table"]
    if not table_path.is_file() or sha256(table_path) != whole["sha256"]:
        errors.append(f"whole-event design table missing or changed: {whole['table']}")
    elif load_json(table_path)["version"] != whole["version"]:
        errors.append(f"whole-event design table is not {whole['version']}")
    listed_v6 = set(whole["reco_configs"])
    frozen_v6 = set(whole["frozen_reco_configs"])
    found_v6 = {str(p.relative_to(ROOT)) for p in (ROOT / "config").glob("*reco_v[67]*.json")} - frozen_v6
    if listed_v6 != found_v6:
        errors.append(f"v6 reco config list mismatch: unlisted={sorted(found_v6 - listed_v6)} missing={sorted(listed_v6 - found_v6)}")
    for rel in sorted(listed_v6 & found_v6):
        old = {"calo_designs", "container_design", "smearing_scenarios"} & load_json(ROOT / rel).keys()
        if old or load_json(ROOT / rel).get("calo_design_table", whole["table"]) != whole["table"]:
            errors.append(f"{rel}: v6 configs use the whole-event table only (found {sorted(old)})")

    fcc_cfg = cfg["software"]["fccanalyses"]
    fcc_dir = ROOT / fcc_cfg["checkout"]
    if not fcc_dir.is_dir():
        print(f"warning: FCCAnalyses checkout not present: {fcc_cfg['checkout']}")
    else:
        try:
            commit = subprocess.check_output(
                ["git", "-C", str(fcc_dir), "rev-parse", "HEAD"], text=True).strip()
            branch = subprocess.check_output(
                ["git", "-C", str(fcc_dir), "branch", "--show-current"], text=True).strip()
        except subprocess.CalledProcessError as exc:
            errors.append(f"cannot inspect FCCAnalyses checkout: {exc}")
        else:
            if commit != fcc_cfg["commit"]:
                errors.append(f"FCCAnalyses commit mismatch: {commit}")
            if branch != fcc_cfg["branch"]:
                errors.append(f"FCCAnalyses branch mismatch: {branch}")
        executable = fcc_dir / fcc_cfg["executable"].split("external/FCCAnalyses/", 1)[-1]
        if not executable.is_file():
            errors.append(f"missing FCCAnalyses executable: {executable}")

    samples_cfg = cfg["central_samples"]
    base = Path(samples_cfg["base"])
    if args.check_eos:
        try:
            import uproot
        except Exception as exc:  # pragma: no cover - environment-specific
            errors.append(f"uproot unavailable for --check-eos: {exc}")
            uproot = None
        if uproot is not None:
            for name, sample in samples_cfg["samples"].items():
                directory = base / sample["path"]
                if not directory.is_dir():
                    errors.append(f"missing central sample directory: {directory}")
                    continue
                files = sorted(p for p in directory.iterdir()
                               if p.is_file() and p.name.endswith(".root"))
                if len(files) != sample["files_present"]:
                    errors.append(f"{name}: files_present={len(files)}, expected {sample['files_present']}")
                if not files:
                    continue
                try:
                    with uproot.open(files[0]) as root:
                        if "podio_metadata" not in root:
                            errors.append(f"{name}: first file lacks podio_metadata: {files[0]}")
                        tree = root["events"]
                        branches, digest = schema_hash(tree)
                        if branches != samples_cfg["schema"]["branches"]:
                            errors.append(f"{name}: branch count {branches}, expected {samples_cfg['schema']['branches']}")
                        if digest != samples_cfg["schema"]["schema_hash_prefix"]:
                            errors.append(f"{name}: schema hash {digest}, expected {samples_cfg['schema']['schema_hash_prefix']}")
                        if int(tree.num_entries) != samples_cfg["schema"]["events_per_file"]:
                            errors.append(f"{name}: first file entries {tree.num_entries}")
                except Exception as exc:
                    errors.append(f"{name}: cannot inspect {files[0]}: {exc}")

    if errors:
        print("Central configuration check FAILED:")
        for error in errors:
            print(f"  - {error}")
        return 1
    print("Central configuration check OK")
    print(f"  canonical table: {canonical_rel} ({designs_cfg['version']})")
    print(f"  whole-event table: {whole['table']} ({whole['version']}), {len(listed_v6)} reco configs")
    print(f"  reference design: {designs_cfg['reference_name']}")
    print(f"  detector cards: {len(cfg.get('detector_cards', {}))}")
    print(f"  generation scenarios: {len(cfg.get('generation_scenarios', {}))}")
    recipes = cfg.get("calo_production_recipes", {})
    print(f"  production recipes: {len(recipes.get('modes', {}))} modes; "
          f"{len(recipes.get('common', {}).get('emulated_designs', []))} emulated designs")
    print(f"  active v3 reco configs: {len(listed)}")
    print(f"  FCCAnalyses: {fcc_cfg['branch']} {fcc_cfg['commit']}")
    if args.check_eos:
        print(f"  central samples checked on EOS: {len(samples_cfg['samples'])}")
    else:
        print("  central samples: not read (use --check-eos)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
