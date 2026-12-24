#!/usr/bin/env python3
"""Check saved dual-center activity against the original reconstructed objects.

Use only a bounded Stage 1 trial and the Delphes file that produced it. This
independently checks cone geometry, the Λ hemisphere and daughter exclusions;
the separate validate_stage1_activity.py checks the charged d0 fields.
"""

import argparse
import json
import math
from pathlib import Path

import awkward as ak
import numpy as np
import uproot


RADII = {"R02": 0.2, "R03": 0.3, "R05": 0.5,
         "R07": 0.7, "R10": 1.0, "R20": 2.0}
RAW = "ReconstructedParticles/ReconstructedParticles."


def eta_phi(momentum):
    px, py, pz = momentum
    pt = math.hypot(px, py)
    return ((math.asinh(pz / pt), math.atan2(py, px)) if pt > 0 else
            (math.nan, math.nan))


def delta_r(first, second):
    eta1, phi1 = eta_phi(first)
    eta2, phi2 = eta_phi(second)
    if not math.isfinite(eta1) or not math.isfinite(eta2):
        return math.inf
    delta_phi = math.atan2(math.sin(phi1 - phi2), math.cos(phi1 - phi2))
    return math.hypot(eta1 - eta2, delta_phi)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--stage1", type=Path, required=True)
    ap.add_argument("--event-limit", type=int, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not 0 < args.event_limit <= 1000:
        ap.error("Use a bounded trial of at most 1,000 input events")

    raw_branches = [RAW + field for field in
                    ("momentum.x", "momentum.y", "momentum.z", "energy", "charge")]
    with uproot.open(args.raw, handler=uproot.source.file.MemmapSource) as source:
        raw = source["events"].arrays(raw_branches, entry_stop=args.event_limit,
                                      library="ak")
    with uproot.open(args.stage1, handler=uproot.source.file.MemmapSource) as source:
        stage = source["events"].arrays(library="ak")
    checked_candidates = checked_values = 0
    for event in range(len(stage)):
        raw_entry = int(stage["event_entry"][event])
        if raw_entry < 0 or raw_entry >= args.event_limit:
            raise ValueError(f"Stage 1 event_entry {raw_entry} outside bounded raw input")
        momentum = np.stack([np.asarray(raw[RAW + "momentum." + axis][raw_entry],
                                        dtype=np.float64) for axis in "xyz"], axis=1)
        energy = np.asarray(raw[RAW + "energy"][raw_entry], dtype=np.float64)
        charge = np.asarray(raw[RAW + "charge"][raw_entry], dtype=np.float64)
        axis = np.array([stage[f"thrust_{axis}"][event] for axis in "xyz"],
                        dtype=np.float64)
        for slot in range(len(stage["lb_mass"][event])):
            ip, ii, ig = [int(stage[f"lb_{leg}_index"][event][slot])
                          for leg in ("proton", "pion", "photon")]
            fitted_lambda = np.array([
                stage[f"lb_lambda_p{axis}"][event][slot] for axis in "xyz"],
                dtype=np.float64)
            lambda_side = float(np.dot(axis, fitted_lambda))
            for prefix, center in (("iso", momentum[ig]),
                                   ("lambda0_iso", fitted_lambda)):
                for cone, radius in RADII.items():
                    groups = {kind: [] for kind in ("all", "charged", "neutral")}
                    for j, p in enumerate(momentum):
                        # The candidate photon is skipped by the C++ loop.
                        if j == ig or not np.all(np.isfinite(p)) or not math.isfinite(energy[j]):
                            continue
                        if not lambda_side * float(np.dot(axis, p)) > 0:
                            continue
                        if not delta_r(center, p) < radius:
                            continue
                        if j not in (ip, ii):
                            groups["all"].append(j)
                        if charge[j] != 0:
                            if j not in (ip, ii):
                                groups["charged"].append(j)
                        else:
                            groups["neutral"].append(j)
                    for kind, members in groups.items():
                        vectors = momentum[members]
                        summed = vectors.sum(axis=0) if members else np.zeros(3)
                        expected = dict(zip(("px", "py", "pz"), summed))
                        expected.update(p=float(np.linalg.norm(summed)),
                                        energy=float(energy[members].sum()),
                                        n=len(members))
                        for metric, value in expected.items():
                            name = f"{prefix}_{cone}_{kind}_{metric}"
                            actual = float(stage[name][event][slot])
                            if not math.isclose(actual, value, rel_tol=2e-5,
                                                abs_tol=2e-4):
                                raise ValueError(
                                    f"{name} differs at event {raw_entry}, slot {slot}: "
                                    f"stored {actual}, recomputed {value}")
                            checked_values += 1
            checked_candidates += 1
    result = {"raw": str(args.raw), "stage1": str(args.stage1),
              "input_event_limit": args.event_limit,
              "candidate_bearing_events": len(stage),
              "candidates": checked_candidates,
              "activity_values_checked": checked_values,
              "geometry_and_daughter_exclusions": "passed"}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
