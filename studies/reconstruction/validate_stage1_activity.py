#!/usr/bin/env python3
"""Validate new stage-1 isolation, Armenteros and hemisphere pair branches."""

import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from armenteros import from_three_momenta


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trial", type=Path, required=True)
    ap.add_argument("--baseline", type=Path)
    ap.add_argument("--event-limit", type=int, required=True)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    with uproot.open(args.trial, handler=uproot.source.file.MemmapSource) as root:
        tree = root["events"]
        data = tree.arrays(library="ak", how=dict)
    event_ids = ak.to_numpy(data["event_entry"])
    if np.any(event_ids >= args.event_limit):
        raise ValueError("Trial contains events outside the requested limit")
    sizes = ak.to_numpy(ak.num(data["lb_mass"]))
    if not np.array_equal(sizes, ak.to_numpy(data["n_lb"])):
        raise ValueError("Candidate multiplicity mismatch")
    n = int(sizes.sum())
    candidate_xyz = [ak.to_numpy(ak.flatten(data[f"lb_p{axis}"]))
                     for axis in "xyz"]
    thrust_xyz = [np.repeat(ak.to_numpy(data[f"thrust_{axis}"]), sizes)
                  for axis in "xyz"]
    dot = sum(a*b for a, b in zip(candidate_xyz, thrust_xyz))
    denom = np.sqrt(sum(a*a for a in candidate_xyz))*np.sqrt(
        sum(a*a for a in thrust_xyz))
    expected_cos = np.divide(dot, denom, out=np.full(n, -999.), where=denom > 0)
    if not np.allclose(expected_cos, ak.to_numpy(ak.flatten(data["lb_thrust_cos"])),
                       atol=1e-5):
        raise ValueError("Lambda_b thrust cosine mismatch")
    for axis in "xyz":
        candidate = ak.to_numpy(ak.flatten(data[f"lb_p{axis}"]))
        opposite = ak.to_numpy(ak.flatten(data[f"opp_hemi_p{axis}"]))
        balance = ak.to_numpy(ak.flatten(data[f"z_partial_p{axis}"]))
        if not np.allclose(candidate+opposite, balance, atol=1e-4):
            raise ValueError(f"Opposite-hemisphere momentum balance mismatch: {axis}")
    opposite_xyz = [ak.to_numpy(ak.flatten(data[f"opp_hemi_p{axis}"]))
                    for axis in "xyz"]
    if not np.allclose(np.sqrt(sum(a*a for a in opposite_xyz)),
                       ak.to_numpy(ak.flatten(data["opp_hemi_p"])), atol=1e-4):
        raise ValueError("Opposite-hemisphere momentum magnitude mismatch")
    closure_xyz = [ak.to_numpy(ak.flatten(data[f"z_partial_p{axis}"]))
                   for axis in "xyz"]
    if not np.allclose(np.sqrt(sum(a*a for a in closure_xyz)),
                       ak.to_numpy(ak.flatten(data["z_partial_deltaP"])), atol=1e-4):
        raise ValueError("Partial Z momentum closure magnitude mismatch")
    candidate_energy = ak.to_numpy(ak.flatten(data["lb_energy"]))
    opposite_energy = ak.to_numpy(ak.flatten(data["opp_hemi_energy"]))
    ecm = 91.2
    if not np.allclose(candidate_energy+opposite_energy-ecm,
                       ak.to_numpy(ak.flatten(data["z_partial_deltaE"])), atol=1e-4):
        raise ValueError("Partial Z energy closure mismatch")
    full_xyz = [ak.to_numpy(ak.flatten(data[f"z_full_p{axis}"]))
                for axis in "xyz"]
    if not np.allclose(np.sqrt(sum(a*a for a in full_xyz)),
                       ak.to_numpy(ak.flatten(data["z_full_deltaP"])), atol=1e-4):
        raise ValueError("Full Z momentum closure magnitude mismatch")
    centers = ("iso", "lambda0_iso") if "lambda0_iso_R02_all_n" in data else ("iso",)
    wide_cone = "R20" if "iso_R20_all_n" in data else "R70"
    for center in centers:
        for cone in ("R02", "R03", "R05", "R07", "R10", wide_cone):
            for name in ("all", "charged", "neutral"):
                prefix = f"{center}_{cone}_{name}_"
                for metric in ("px", "py", "pz", "p", "energy", "n"):
                    if not np.array_equal(ak.to_numpy(ak.num(data[prefix+metric])), sizes):
                        raise ValueError(f"Wrong candidate-vector length: {prefix+metric}")
                xyz = [ak.to_numpy(ak.flatten(data[prefix+"p"+axis])) for axis in "xyz"]
                magnitude = ak.to_numpy(ak.flatten(data[prefix+"p"]))
                if not np.allclose(np.sqrt(sum(x*x for x in xyz)), magnitude, atol=1e-4):
                    raise ValueError(f"Momentum magnitude inconsistent: {prefix}")
            for metric in ("px", "py", "pz", "energy", "n"):
                all_values = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_all_{metric}"]))
                charged = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_charged_{metric}"]))
                neutral = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_neutral_{metric}"]))
                if not np.allclose(all_values, charged+neutral, atol=1e-4):
                    raise ValueError(f"All != charged + neutral: {center}/{cone}/{metric}")
            count = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_charged_n_d0"]))
            charged_n = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_charged_n"]))
            if np.any(count > charged_n):
                raise ValueError("More linked d0 values than charged objects")
            for metric in ("d0_min", "d0_max", "absd0_min", "absd0_max"):
                values = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_charged_{metric}"]))
                if not np.all(values[count == 0] == -999):
                    raise ValueError(f"Missing d0 sentinel inconsistent: {metric}")
            low = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_charged_d0_min"]))
            high = ak.to_numpy(ak.flatten(data[f"{center}_{cone}_charged_d0_max"]))
            if np.any(low[count > 0] > high[count > 0]):
                raise ValueError("Signed d0 minimum exceeds maximum")

    proton = np.stack([ak.to_numpy(ak.flatten(data[f"lb_proton_p{axis}"]))
                       for axis in "xyz"], axis=1)
    pion = np.stack([ak.to_numpy(ak.flatten(data[f"lb_pion_p{axis}"]))
                     for axis in "xyz"], axis=1)
    signs = ak.to_numpy(ak.flatten(data["lb_sign"]))
    alpha, qt = from_three_momenta(proton, pion, signs)
    if not np.allclose(alpha, ak.to_numpy(ak.flatten(data["arm_alpha"])), atol=1e-5):
        raise ValueError("Armenteros alpha differs from fitted three-vectors")
    if not np.allclose(qt, ak.to_numpy(ak.flatten(data["arm_qt"])), atol=1e-5):
        raise ValueError("Armenteros qT differs from fitted three-vectors")
    for event in range(len(event_ids)):
        for slot in range(int(sizes[event])):
            raw = set(ak.to_list(data["gamma_combo_other_gamma_index"][event][slot]))
            hemi_all = set(ak.to_list(data["gamma_combo_same_hemi_all_index"][event][slot]))
            hemi_selected = set(ak.to_list(
                data["gamma_combo_same_hemi_selected_index"][event][slot]))
            if not hemi_selected <= hemi_all <= raw:
                raise ValueError("Same-hemisphere partner lists are not nested")
            for mass_branch, index_branch in (
                    ("gamma_combo_same_hemi_all_mass", "gamma_combo_same_hemi_all_index"),
                    ("gamma_combo_same_hemi_selected_mass", "gamma_combo_same_hemi_selected_index")):
                if len(data[mass_branch][event][slot]) != len(data[index_branch][event][slot]):
                    raise ValueError("Photon pair masses and indices differ in length")
    result = {"trial": str(args.trial), "event_limit": args.event_limit,
              "candidate_bearing_events": len(event_ids), "candidates": n,
              "lb_thrust_and_partial_z_closure": "passed",
              "isolation_decomposition": "passed", "armenteros_vectors": "passed",
              "same_hemi_pair_nesting": "passed"}
    if args.baseline:
        with uproot.open(args.baseline, handler=uproot.source.file.MemmapSource) as root:
            prior = root["events"].arrays(["event_entry", "n_lb", "lb_mass"],
                                            library="ak", how=dict)
        current = {int(entry): ak.to_list(masses) for entry, masses in
                   zip(data["event_entry"], data["lb_mass"])}
        old = {int(entry): ak.to_list(masses) for entry, masses in
               zip(prior["event_entry"], prior["lb_mass"])
               if entry < args.event_limit}
        if current.keys() != old.keys():
            raise ValueError("Candidate-bearing event set changed from baseline")
        for entry in current:
            if not np.allclose(current[entry], old[entry], atol=1e-5):
                raise ValueError(f"Candidate masses changed in event {entry}")
        result["baseline"] = str(args.baseline)
        result["candidate_set_and_masses_vs_baseline"] = "passed"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
