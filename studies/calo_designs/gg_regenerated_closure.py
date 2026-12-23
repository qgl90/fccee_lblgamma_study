#!/usr/bin/env python3
"""Compare existing B_s → γγ Delphes samples only on identical generated records."""
import argparse
import hashlib
from contextlib import ExitStack
import json
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "mva"))
from entry_map import CentralIndex

LIMIT = 1000
GEN = tuple("Particle/Particle." + x for x in (
    "PDG", "generatorStatus", "momentum.x", "momentum.y", "momentum.z", "mass",
    "parents_begin", "parents_end", "daughters_begin", "daughters_end",
)) + ("Particle#0/Particle#0.index", "Particle#1/Particle#1.index")
RECO = tuple("ReconstructedParticles/ReconstructedParticles." + x for x in (
    "momentum.x", "momentum.y", "momentum.z", "energy",
))
PHOTON_FIELDS = ("px", "py", "pz", "energy")
CRYSTAL_MASS = "gg_mass_calo_idea_crystal"


def fingerprints(tree):
    cols = tree.arrays(GEN, entry_stop=LIMIT, how=tuple)
    return [tuple(np.asarray(v).tobytes() for v in row) for row in zip(*cols)]


def paired_entries(reference, alternative):
    """Match unique full ordered kinematic fingerprints; never pair by seed or entry."""
    if len(set(reference)) != len(reference) or len(set(alternative)) != len(alternative):
        raise ValueError("ambiguous generated-event fingerprint")
    lookup = {key: i for i, key in enumerate(alternative)}
    return {i: lookup[key] for i, key in enumerate(reference) if key in lookup}


def candidate_rows(stage0, stage1, *, reference):
    """Map Stage 1 entries back to input and verify both stored photon four-vectors."""
    fields = ["gg_mass", "gg_truth_matched", "gg_mc_index", "gg_mc_pdg", "reco_mc_index"]
    fields += [f"gg_photon{i}_{x}" for i in (1, 2) for x in ("index", *PHOTON_FIELDS)]
    if reference:
        fields += ["input_entry", "input_file_hash", CRYSTAL_MASS]
    rows = stage1.arrays(fields)
    if reference and len(set(ak.to_list(rows.input_file_hash))) != 1:
        raise ValueError("reference Stage 1 does not identify a single input file")
    if stage0.num_entries > LIMIT:
        raise ValueError("expected a single bounded input chunk (at most 1,000 events)")
    reco = stage0.arrays(RECO, how=tuple)
    index = None if reference else CentralIndex(stage0)
    entries, truth = set(), {}
    n_candidates = 0
    for row in rows:
        n_reco = len(row.reco_mc_index)
        p = int(row.gg_photon1_index[0])
        entry = int(row.input_entry) if reference else index.find(n_reco, p, row.gg_photon1_energy[0])
        if not 0 <= entry < stage0.num_entries or entry in entries:
            raise ValueError(f"unmatched or duplicate reconstructed event: input entry {entry}")
        entries.add(entry)
        n_candidates += len(row.gg_mass)
        for i in (1, 2):
            idx = ak.to_numpy(row[f"gg_photon{i}_index"])
            if np.any((idx < 0) | (idx >= n_reco)) or len(reco[0][entry]) != n_reco:
                raise ValueError(f"invalid reconstructed multiplicity or photon index at entry {entry}")
            for col, field in zip(reco, PHOTON_FIELDS):
                if not np.array_equal(ak.to_numpy(col[entry][idx]), ak.to_numpy(row[f"gg_photon{i}_{field}"])):
                    raise ValueError(f"photon {i} {field} disagrees with Stage 0 at entry {entry}")
        for k in np.flatnonzero(ak.to_numpy(row.gg_truth_matched) == 1):
            parent, pdg = int(row.gg_mc_index[k]), int(row.gg_mc_pdg[k])
            key = (entry, parent, pdg)
            if parent < 0 or abs(pdg) != 531 or key in truth:
                raise ValueError(f"invalid or duplicate signal parent at entry {entry}: {key}")
            truth[key] = (float(row.gg_mass[k]), float(row[CRYSTAL_MASS][k]) if reference else None)
    return entries, truth, n_candidates


def stats(values):
    if not values:
        return {"candidates": 0, "median_mev": None, "half68_mev": None}
    q16, q50, q84 = np.percentile(values, [16, 50, 84]) * 1000
    return {"candidates": len(values), "median_mev": float(q50), "half68_mev": float((q84 - q16) / 2)}


def paired_bootstrap(entries, crystal, regenerated, *, draws=2000, seed=20261211):
    """Sample whole events together; compare the two distributions on every draw."""
    groups = {}
    for i, entry in enumerate(entries):
        groups.setdefault(entry, []).append(i)
    events = list(groups.values())
    if len(events) < 2:
        return None
    rng = np.random.default_rng(seed)
    crystal, regenerated = np.asarray(crystal), np.asarray(regenerated)
    differences = np.empty(draws)
    for i, sample in enumerate(rng.integers(len(events), size=(draws, len(events)))):
        idx = np.concatenate([events[j] for j in sample])
        q16, q84 = np.percentile([crystal[idx], regenerated[idx]], [16, 84], axis=1)
        widths = (q84 - q16) * 500
        differences[i] = widths[0] - widths[1]
    return {"events": len(events), "draws": draws, "seed": seed,
            "crystal_minus_regenerated_half68_mev_ci95": np.percentile(differences, [2.5, 97.5]).tolist()}


def compare(reference, upstream, pairs):
    ref_events, ref_truth, ref_candidates = reference
    up_events, up_truth, up_candidates = upstream
    overlap = set(pairs)
    up_overlap = set(pairs.values())
    selected = [(k, v, up_truth[(pairs[k[0]], *k[1:])]) for k, v in ref_truth.items()
                if k[0] in pairs and (pairs[k[0]], *k[1:]) in up_truth]
    common = sorted((key, ref, up) for key, ref, up in selected if np.isfinite(ref[1]) and ref[1] > 0)
    nominal = [ref[0] for _, ref, _ in common]
    crystal = [ref[1] for _, ref, _ in common]
    full = [up[0] for _, _, up in common]
    return {
        "total_stage1_candidates": {"original": ref_candidates, "regenerated_upstream_idea": up_candidates},
        "candidate_event_cutflow": {
            "generated_pairs": len(pairs),
            "original_candidate_events": len(ref_events & overlap),
            "regenerated_candidate_events": len(up_events & up_overlap),
            "original_truth_matched_events": len({k[0] for k in ref_truth if k[0] in overlap}),
            "regenerated_truth_matched_events": len({k[0] for k in up_truth if k[0] in up_overlap}),
            "both_truth_matched_same_parent_candidates": len(selected),
            "both_truth_matched_same_parent_events": len({k[0] for k, _, _ in selected}),
            "valid_crystal_candidates": len(common),
            "valid_crystal_events": len({k[0] for k, _, _ in common}),
            "valid_crystal_candidates_by_parent_pdg": {
                str(pdg): sum(k[2] == pdg for k, _, _ in common) for pdg in (531, -531)
            },
        },
        "mass_on_common_candidates": {
            "original": stats(nominal), "emulated_crystal_v3": stats(crystal),
            "regenerated_upstream_idea": stats(full),
            "emulated_minus_regenerated": stats([a - b for a, b in zip(crystal, full)]),
        },
        "paired_bootstrap": paired_bootstrap([key[0] for key, _, _ in common], crystal, full),
    }


def input_metadata(path):
    with path.open("rb") as source:
        return {"path": str(path), "sha256": hashlib.file_digest(source, "sha256").hexdigest()}


def run(paths):
    with ExitStack() as stack:
        files = {k: stack.enter_context(uproot.open(v)) for k, v in paths.items()}
        trees = {k: v["events"] for k, v in files.items()}
        keys = ["original_stage0", "upstream_stage0", "alfa_stage0"]
        if any(not 0 < trees[k].num_entries <= LIMIT for k in keys):
            raise ValueError("each Stage 0 input must be a nonempty chunk of at most 1,000 events")
        for stage in ("original", "upstream"):
            n = files[f"{stage}_stage1"]["eventsProcessed"].member("fVal")
            if n != trees[f"{stage}_stage0"].num_entries:
                raise ValueError(f"{stage} Stage 1 counter disagrees with its Stage 0 input")
        original, upstream, alfa = (fingerprints(trees[k]) for k in keys)
        pairs = paired_entries(original, upstream)
        report = compare(candidate_rows(trees["original_stage0"], trees["original_stage1"], reference=True),
                         candidate_rows(trees["upstream_stage0"], trees["upstream_stage1"], reference=False), pairs)
    return {
        "scenario": "bs_gg_historical_seed_78501_regenerated_overlap",
        "inputs": {k: input_metadata(v) for k, v in paths.items()},
        "pairing": {"fields": GEN, "original_events": len(original), "upstream_events": len(upstream),
                    "alfa_events": len(alfa), "original_upstream_pairs": len(pairs),
                    "original_upstream_same_entry": sum(i == j for i, j in pairs.items()),
                    "original_alfa_pairs": len(paired_entries(original, alfa)),
                    "upstream_alfa_pairs": len(paired_entries(upstream, alfa))},
        "limitations": ["Historical overlap only, not a representative random subset or a new generation.",
                        "Seed equality is not event identity. No ALFA paired response is inferred.",
                        "Truth matching is diagnostic after the same observable candidate builder; no BDT/veto.",
                        "The v3 emulation is conditional on original IDEA reconstruction; it is not a detector rerun."],
        **report,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original-stage0", "original-stage1", "upstream-stage0", "upstream-stage1", "alfa-stage0", "out"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = vars(parser.parse_args())
    out = args.pop("out")
    out.write_text(json.dumps(run(args), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
