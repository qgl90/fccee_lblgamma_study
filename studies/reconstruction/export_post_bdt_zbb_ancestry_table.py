#!/usr/bin/env python3
"""Export each fixed-BDT nonmatched Zbb candidate as three named decay chains.

Particle names come from Scikit-HEP ``particle``. The same-hemisphere pi0
status follows from the saved all-raw-photon pi0 veto: its partner set is
a superset of the selected-photon same-Lambda-hemisphere partner set.
"""

import argparse
import json
from pathlib import Path

import pandas as pd
from particle import Particle
from particle.particle.particle import InvalidParticle, ParticleNotFound


def particle_name(pdg):
    code = int(pdg)
    if code == 0:
        return "unrecorded"
    try:
        return f"{Particle.from_pdgid(code).name} ({code})"
    except (InvalidParticle, ParticleNotFound):
        return f"PDG {code} (unlisted in particle)"


def chain(row, leg):
    if row[f"{leg}_mc_index"] < 0:
        return "No unique MC match"
    daughter = particle_name(row[f"{leg}_mc_pdg"])
    mother = particle_name(row[f"{leg}_mc_parent_pdg"])
    grandmother = particle_name(row[f"{leg}_mc_grandparent_pdg"])
    return f"{daughter} ← {mother} ← {grandmother}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    source = pd.read_parquet(args.input)
    frame = source.loc[source.truth_matched.ne(1)].sort_values(
        ["source_id", "event_entry", "candidate_slot"]).copy()
    if frame.duplicated(["source_id", "event_entry"]).any():
        raise ValueError("Requested one row per event, but an event has multiple candidates")
    if not frame.pass_pi0.all():
        raise ValueError("A candidate failed the saved all-raw-photon pi0 veto")
    result = pd.DataFrame({
        "source_id": frame.source_id.to_numpy(),
        "event_entry": frame.event_entry.to_numpy(),
        "candidate_slot": frame.candidate_slot.to_numpy(),
        "proton_candidate_ancestry": [chain(row, "proton") for _, row in frame.iterrows()],
        "pion_candidate_ancestry": [chain(row, "pion") for _, row in frame.iterrows()],
        "photon_candidate_ancestry": [chain(row, "photon") for _, row in frame.iterrows()],
    })
    args.output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.output_dir / "zbb_nonmatched_257_ancestry_chains.csv"
    markdown_path = args.output_dir / "zbb_nonmatched_257_ancestry_chains.md"
    result.to_csv(csv_path, index=False)
    lines = [
        "# Zbb nonmatched candidates after fixed BDT and π⁰ veto",
        "",
        f"Rows: {len(result)}; one candidate and one event per row. The existing BDT input",
        "already passed a π⁰ veto over every raw type-22 partner photon in both",
        "hemispheres. Hence the same 20 MeV π⁰ window using selected photons",
        "in the fitted Λ hemisphere cannot remove any of these rows. This is",
        "a set-containment result; the same-hemisphere partner lists in the old",
        "Zbb ROOT files were not measured separately for these events.",
        "",
        "Chains read `reconstructed daughter MC match ← immediate mother ← first",
        "grandmother`. Names and signed PDG IDs use Scikit-HEP `particle`.",
        "`unrecorded` means PDG code 0 for a missing parent; `No unique MC match`",
        "means the reconstructed daughter has no unique MC association.",
        "",
        "| Proton candidate | Pion candidate | Photon candidate |",
        "|---|---|---|",
    ]
    for row in result.itertuples(index=False):
        event = f"chunk {row.source_id}, event {row.event_entry}, slot {row.candidate_slot}"
        lines.append(f"| **{event}**<br>{row.proton_candidate_ancestry} | "
                     f"{row.pion_candidate_ancestry} | {row.photon_candidate_ancestry} |")
    markdown_path.write_text("\n".join(lines) + "\n")
    summary = {"nonmatched_candidates": len(result),
               "unique_events": int(result[["source_id", "event_entry"]].drop_duplicates().shape[0]),
               "all_pass_existing_raw_pi0": bool(frame.pass_pi0.all()),
               "same_hemi_pi0_pass_is_inferred_by_partner_set_containment": True,
               "pi0_half_window_mev": 20,
               "particle_name_source": "Scikit-HEP particle.Particle.from_pdgid",
               "csv": str(csv_path), "markdown": str(markdown_path)}
    (args.output_dir / "zbb_nonmatched_257_ancestry_chains.json").write_text(
        json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
