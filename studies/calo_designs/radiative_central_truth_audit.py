#!/usr/bin/env python3
"""Audit immediate photon ancestry in a bounded central EDM4hep sample.

This is a generator-record check, not a selection or an Xs/Xd truth label.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

import uproot

FIELDS = ["Particle/Particle.PDG", "Particle/Particle.parents_begin", "Particle/Particle.parents_end",
          "Particle#0/Particle#0.index", "Particle/Particle.daughters_begin",
          "Particle/Particle.daughters_end", "Particle#1/Particle#1.index"]
B_HADRONS = {511, 521, 531, 541, 5122, 5132, 5232, 5332}


def audit(arrays):
    out = {"events": 0, "terminal_b_hadrons": Counter(), "direct_b_gamma_topologies": Counter(),
           "final_photons_by_direct_parent": Counter()}
    for pdg, pb, pe, parents, db, de, daughters in zip(*(arrays[name] for name in FIELDS), strict=True):
        out["events"] += 1
        for i, particle in enumerate(pdg):
            if abs(particle) in B_HADRONS:
                children = tuple(daughters[db[i]:de[i]])
                if any(abs(pdg[j]) == abs(particle) for j in children):
                    # Ignore neutral mixing copies as well as same-sign propagation.
                    continue
                out["terminal_b_hadrons"][str(particle)] += 1
                if any(pdg[j] == 22 for j in children):
                    # Retain signed daughter PDGs. A direct photon is not sufficient to label a transition.
                    out["direct_b_gamma_topologies"][f"{particle} -> {' '.join(map(str, sorted(pdg[j] for j in children)))}"] += 1
            elif particle == 22 and db[i] == de[i]:
                # Keep the complete direct-parent set; multiple links are not counted as independent photons.
                origins = {abs(pdg[j]) for j in parents[pb[i]:pe[i]]}
                out["final_photons_by_direct_parent"]["+".join(map(str, sorted(origins))) or "no_parent"] += 1
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input")
    p.add_argument("--events", type=int, default=1000, choices=range(1, 1001), metavar="1..1000")
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    with uproot.open(args.input) as root:
        tree = root["events"]
        entries = tree.num_entries
        counts = audit(tree.arrays(FIELDS, entry_stop=args.events, library="np", how=dict))
        metadata = root['podio_metadata'].keys()
    payload = {"input": args.input, "input_entries": entries, "podio_metadata_keys": metadata,
               "scope": "First entries only. Photon counts before any cuts; no generator-tune inference or physical branching fractions.", **counts}
    args.out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
