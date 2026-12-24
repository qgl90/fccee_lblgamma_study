#!/usr/bin/env python3
"""Extract the mass-angle fit observables from the v5 Stage 1 tuples.

One row per candidate in the offline pre-BDT region (fitted |m(p pi) - m_Lambda|
<= 12.5 MeV, candidate E(Lb) >= 10.5 GeV) and the toy-fit mass range
4.7 <= m(p pi gamma) <= 6.5 GeV. Signal-like samples keep truth-matched
candidates only; inclusive Z samples keep non-matched candidates only, as in
the v5 weighted comparison. Each row carries the physical weight
N_Z * B_k / sum(eventsProcessed) of its sample, from
config/stage1_v5_weighted_comparison.json (forced eta/pi0 modes: weight 1, no
physical normalisation).

For the pi0/eta veto study each row also carries, for the two same-hemisphere
partner definitions (all type-22 photons, and Photon#0 only), the number of
partners and the smallest |m(gamma gamma) - m_pi0| and |m(gamma gamma) - m_eta|
built from the candidate photon (+inf without partner). For the forced
eta/pi0 modes, truth fields label (evaluation only) direct partial
reconstructions and whether the meson's other photon is among the partners.
"""
import argparse
import glob
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd
import uproot

REPO = Path(__file__).resolve().parents[3]
EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs"
FORCED = f"{EOS}/stage1_v5_forced_modes_1m_20261006"
SAMPLES = {
    "zbb": (f"{EOS}/zbb_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zbb_ecm91/chunk_*.root", False),
    "zcc": (f"{EOS}/zcc_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zcc_ecm91/chunk_*.root", False),
    "zss": (f"{EOS}/zss_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zss_ecm91/chunk_*.root", False),
    "signal": (f"{FORCED}/Lb2LambdaGammaPhysics_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root", True),
    "phsp": (f"{FORCED}/Lb2LambdaGamma_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root", True),
    # Feed-down modes have no lb_truth_matched (the photon parent is the eta/pi0):
    # keep all candidates, shape information only.
    "lambda_eta": (f"{FORCED}/Lb2LambdaEtaPhysics_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root", None),
    "lambda_pi0": (f"{FORCED}/Lb2LambdaPi0Physics_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root", None),
}
BRANCHES = ["lb_mass", "lb_cos_theta_p", "lb_truth_cos_theta_p", "lb_sign",
            "lb_energy", "lb_lambda_mass", "lb_truth_matched"]
PAIRS = {"all": "gamma_combo_same_hemi_all", "sel": "gamma_combo_same_hemi_selected"}
TRUTH = ["lb_proton_index", "lb_photon_index", "lb_lambda_slot", "lambda_truth_matched",
         "reco_mc_parent_index", "reco_mc_parent_pdg", "reco_mc_grandparent_index"]
LAMBDA_MASS, LAMBDA_HALF, E_MIN, M_LO, M_HI = 1.115683, 0.0125, 10.5, 4.7, 6.5
PI0_MASS, ETA_MASS = 0.1349768, 0.547862  # as in config/lb_offline_selections.json


def nearest(masses, reference):
    valid = masses[np.isfinite(masses) & (masses >= 0.)]
    return ak.to_numpy(ak.fill_none(ak.min(abs(valid - reference), axis=-1), np.inf))


def feeddown_truth(a, mask):
    """Per selected candidate: direct partial flag, sister-photon presence and rank."""
    direct, sister_all, sister_nearest_all = [], [], []
    for ev in range(len(a)):
        m = ak.to_numpy(mask[ev])
        if not m.any():
            continue
        parent = ak.to_numpy(a.reco_mc_parent_index[ev])
        ppdg = ak.to_numpy(a.reco_mc_parent_pdg[ev])
        gparent = ak.to_numpy(a.reco_mc_grandparent_index[ev])
        lam_ok = ak.to_numpy(a.lambda_truth_matched[ev])
        for c in np.where(m)[0]:
            g, pr = int(a.lb_photon_index[ev][c]), int(a.lb_proton_index[ev][c])
            meson = parent[g] if 0 <= g < len(parent) else -1
            is_direct = (lam_ok[int(a.lb_lambda_slot[ev][c])] == 1 and meson >= 0
                         and abs(ppdg[g]) in (111, 221) and gparent[g] >= 0
                         and gparent[g] == gparent[pr])
            idx = ak.to_numpy(a.gamma_combo_same_hemi_all_index[ev][c]).astype(int)
            mass = ak.to_numpy(a.gamma_combo_same_hemi_all_mass[ev][c])
            sis = np.array([0 <= j < len(parent) and meson >= 0 and parent[j] == meson for j in idx], bool)
            direct.append(is_direct)
            sister_all.append(bool(sis.any()))
            if sis.any() and is_direct:
                ref = PI0_MASS if abs(ppdg[g]) == 111 else ETA_MASS
                sister_nearest_all.append(bool(sis[np.argmin(np.abs(mass - ref))]))
            else:
                sister_nearest_all.append(False)
    return {"truth_direct_partial": np.array(direct, bool),
            "truth_sister_in_all_partners": np.array(sister_all, bool),
            "truth_sister_is_nearest_all": np.array(sister_nearest_all, bool)}


def read_one(path, matched):
    with uproot.open(path) as f:
        processed = int(f["eventsProcessed"].member("fVal"))
        names = BRANCHES + [f"{b}_{x}" for b in PAIRS.values() for x in ("mass", "index")]
        if matched is None:
            names += TRUTH
        a = f["events"].arrays(names)
    slot = ak.local_index(a.lb_mass)
    entry = ak.broadcast_arrays(np.arange(len(a)), a.lb_mass)[0]
    mask = ((a.lb_energy >= E_MIN) & (abs(a.lb_lambda_mass - LAMBDA_MASS) <= LAMBDA_HALF)
            & (a.lb_mass >= M_LO) & (a.lb_mass <= M_HI))
    if matched is True:
        mask = mask & (a.lb_truth_matched == 1)
    elif matched is False:
        mask = mask & (a.lb_truth_matched != 1)
    cols = {b: ak.to_numpy(ak.flatten(a[b][mask])) for b in BRANCHES}
    cols["event_entry"] = ak.to_numpy(ak.flatten(entry[mask]))
    cols["candidate_slot"] = ak.to_numpy(ak.flatten(slot[mask]))
    for key, branch in PAIRS.items():
        masses = ak.flatten(a[f"{branch}_mass"][mask], axis=1)
        cols[f"n_partner_{key}"] = ak.to_numpy(ak.num(masses, axis=-1))
        cols[f"d_pi0_{key}"] = nearest(masses, PI0_MASS)
        cols[f"d_eta_{key}"] = nearest(masses, ETA_MASS)
    if matched is None:
        cols.update(feeddown_truth(a, mask))
    frame = pd.DataFrame(cols)
    frame["source_file"] = path
    return processed, frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--max-files", type=int, default=0, help="per sample; 0 = all")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--samples", default=",".join(SAMPLES))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((REPO / "config/stage1_v5_weighted_comparison.json").read_text())
    br = cfg["branching_fractions"]
    numerator = {"zbb": cfg["N_Z"] * br["Zbb"], "zcc": cfg["N_Z"] * br["Zcc"],
                 "zss": cfg["N_Z"] * br["Zss"]}
    numerator["signal"] = (cfg["N_Z"] * br["Zbb"] * 2. * cfg["f_Lambdab_per_b"]
                           * br["Lb_to_Lambda_gamma"] * br["Lambda_to_p_pi"])
    numerator["phsp"] = numerator["signal"]
    summary = {"selection": {"lambda_half_window_gev": LAMBDA_HALF, "lb_energy_min_gev": E_MIN,
                             "lb_mass_range_gev": [M_LO, M_HI]}, "normalisation": cfg, "samples": {}}
    for name in args.samples.split(","):
        pattern, matched = SAMPLES[name]
        files = sorted(glob.glob(pattern))
        if args.max_files:
            files = files[:args.max_files]
        with ThreadPoolExecutor(args.workers) as ex:
            results = list(ex.map(lambda p: read_one(p, matched), files))
        processed = sum(r[0] for r in results)
        frame = pd.concat([r[1] for r in results], ignore_index=True)
        frame["sample"] = name
        weight = numerator[name] / processed if name in numerator else 1.0
        frame["weight"] = weight
        out = args.output_dir / f"{name}.parquet"
        frame.to_parquet(out, index=False)
        summary["samples"][name] = {"glob": pattern, "files": len(files), "events_processed": processed,
                                    "candidates": len(frame), "candidate_weight": weight,
                                    "expected_candidates": float(weight * len(frame)) if name in numerator else None,
                                    "truth_selection": {True: "matched", False: "non-matched", None: "all"}[matched]}
        print(name, json.dumps(summary["samples"][name]), flush=True)
    (args.output_dir / "extraction_summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
