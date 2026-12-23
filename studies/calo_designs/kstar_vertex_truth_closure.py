#!/usr/bin/env python3
"""Check mass-free photon-energy kinematics in existing forced Stage-0 EDM4hep."""
import argparse
import json
from pathlib import Path

import numpy as np
import uproot

from radiative_central_truth_audit import FIELDS


VECTORS = [[f"Particle/Particle.{name}.{axis}" for axis in "xyz"] for name in ("momentum", "vertex")]


def production_index(index, species, pdg, begin, end, parents):
    """Collapse generator propagation and mixing copies of the neutral parent."""
    index = int(index)
    seen = {index}
    while True:
        copies = [int(j) for j in parents[begin[index]:end[index]] if abs(pdg[j]) == species]
        if not copies:
            return index
        if len(copies) != 1 or copies[0] in seen:
            raise ValueError("ambiguous or cyclic B propagation in the generator record")
        index = copies[0]
        seen.add(index)


def audit(tree, parent, events):
    # Signal parent and the sibling resonance/photon are identified before detector effects.
    keys = [*FIELDS, *VECTORS[0], *VECTORS[1]]
    inputs = tree.arrays(keys, entry_stop=events, library="np", how=dict)
    sin_theta, residual, flight = [], [], []
    degenerate = 0
    collapsed = 0
    n_matched = 0
    for pdg, pb, pe, parents, db, de, links, px, py, pz, vx, vy, vz in zip(
            *(inputs[key] for key in keys), strict=True):
        p, v = np.column_stack((px, py, pz)), np.column_stack((vx, vy, vz))
        for i in np.flatnonzero(abs(pdg) == parent):
            children = links[db[i]:de[i]]
            topology = sorted(abs(pdg[children]))
            if topology != [22, 313]:
                continue
            n_matched += 1
            g, k = sorted(children, key=lambda j: abs(pdg[j]))
            prod = production_index(i, parent, pdg, pb, pe, parents)
            if prod != i:
                collapsed += 1
            b = v[k] - v[prod]
            length = np.linalg.norm(b)
            energy = np.linalg.norm(p[g])
            if length == 0 or energy == 0:
                degenerate += 1
                continue
            b /= length
            n = p[g] / energy
            n_perp = n - (n @ b) * b
            sine = np.linalg.norm(n_perp)
            if sine == 0:
                degenerate += 1
                continue
            e_kin = -(p[k] @ n_perp) / (sine * sine)
            sin_theta.append(sine)
            flight.append(length)
            residual.append((e_kin - energy) / energy)
    if not residual:
        raise ValueError("no valid forced B→K*γ decays in this input")
    qs = [0.01, 0.05, 0.5, 0.95, 0.99]
    return {
        "events_read": len(inputs[keys[0]]), "matched_decays": n_matched,
        "decays_with_generator_parent_copies": collapsed,
        "degenerate_zero_flight_or_angle": degenerate, "quantile_levels": qs,
        "sin_theta_bgamma": np.quantile(sin_theta, qs).tolist(),
        "flight_mm": np.quantile(flight, qs).tolist(),
        "fractional_energy_residual": np.quantile(residual, qs).tolist(),
        "abs_fractional_energy_residual_max": float(np.max(np.abs(residual))),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bd", required=True)
    parser.add_argument("--bs", required=True)
    parser.add_argument("--events", type=int, choices=range(1, 1001), default=1000, metavar="1..1000")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = {"scope": "Generator-level kinematic closure, no reconstructed PV/SV, track errors or ECAL. Not an efficiency or detector resolution."}
    for name, pdg, path in (("bd", 511, args.bd), ("bs", 531, args.bs)):
        with uproot.open(path) as root:
            out[name] = {"input": path, **audit(root["events"], pdg, args.events)}
    args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
