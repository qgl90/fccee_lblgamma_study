#!/usr/bin/env python3
"""Check the archived Kπγ survivor excess without reading a new inclusive sample.

All rate arithmetic uses the frozen job counters; raw checks read only indexed
survivors, so cannot determine an unbiased generator branching fraction.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot

from kstar_programme_baseline import REPO, REFERENCE
from radiative_central_truth_audit import FIELDS

ARCHIVE = Path("docs/data/survivors_kst_cut0p9_20261206.json")
TRAINING = Path("docs/data/mode_bdt_kst_20261205.json")
STATUS = Path("work/condor_tasks/zbb_v5_mva_kst/stage1/status")
INDEX = [f"bk_{s}_index" for s in ("kaon", "pion", "photon")]
ASSOC = [f"MCRecoAssociations#{i}/MCRecoAssociations#{i}.index" for i in (0, 1)]
PYTHIA_DATA = Path("/cvmfs/sw.hsf.org/spackages6/pythia8/8.306/x86_64-centos7-gcc11.2.0-opt/"
                   "gvt4n/share/Pythia8/xmldoc/ParticleData.xml")


def split_test(seed, file, entry):
    h = int(hashlib.sha1(f"{seed}:zbb:{Path(file).name}:{entry}".encode()).hexdigest()[:8], 16)
    return h / float(0xFFFFFFFF) >= 0.75


def winners(records, input_by_output):
    """Rank on the frozen score, then the stored slot. Never look at truth to rank."""
    best = {}
    for r in records:
        key = (input_by_output[r["file"]], r["central_entry"])
        if key not in best or (r["score"], -r["slot"]) > (best[key]["score"], -best[key]["slot"]):
            best[key] = r
    return best


def check_chain(pdg, db, de, daughter, parent, tracks, photon, *, decay_sign=None):
    """Check a strict signed direct Bd→K*γ, K*→K±π∓ chain by MC indices."""
    if abs(pdg[parent]) != 511:
        return False
    sign = decay_sign if decay_sign is not None else (1 if pdg[parent] > 0 else -1)
    direct = list(daughter[db[parent]:de[parent]])
    if len(direct) != 2 or photon not in direct or pdg[photon] != 22:
        return False
    kstar = next(j for j in direct if j != photon)
    return (pdg[kstar] == sign * 313
            and sorted(daughter[db[kstar]:de[kstar]]) == sorted(tracks)
            and sorted(pdg[tracks]) == sorted((321 * sign, -211 * sign)))


def raw_check(item):
    (input_file, central_entry), r = item
    with uproot.open(r["file"]) as root:
        tree = root["events"]
        pos = np.flatnonzero(tree["event_entry"].array(library="np") == r["event_entry"])
        if len(pos) != 1:
            raise ValueError(f"ambiguous Stage-1 row: {r['file']} / {r['event_entry']}")
        row = int(pos[0])
        keys = [*INDEX, "bk_mc_index", "reco_mc_index", "bk_mass"]
        a = tree.arrays(keys, entry_start=row, entry_stop=row + 1, library="ak", how=dict)
        slot = r["slot"]
        reco = [int(a[k][0, slot]) for k in INDEX]
        mc = [int(a["reco_mc_index"][0, j]) for j in reco]
        parent = int(a["bk_mc_index"][0, slot])
        if parent < 0 or min(mc) < 0 or a["bk_mass"][0, slot] != r["mass"]:
            return "stage1_mismatch"
    with uproot.open(input_file) as root:
        keys = [*FIELDS, *ASSOC]
        a = root["events"].arrays(keys, entry_start=central_entry, entry_stop=central_entry + 1,
                                  library="np", how=dict)
        pdg, pb, pe, parents, db, de, daughter, ar, am = (a[k][0] for k in keys)
    if any(list(am[ar == i]) != [j] for i, j in zip(reco, mc, strict=True)):
        return "association_mismatch"
    sign = 1 if pdg[parent] > 0 else -1
    for label, decay_sign in (("same_sign", sign), ("opposite_sign", -sign)):
        if check_chain(pdg, db, de, daughter, parent, mc[:2], mc[2], decay_sign=decay_sign):
            from_bd = any(abs(pdg[i]) == 511 for i in parents[pb[parent]:pe[parent]])
            return f"{label}_direct_{int(pdg[parent]):+d}_after_Bd_parent_{from_bd}"
    direct = daughter[db[parent]:de[parent]]
    return f"other: {int(pdg[parent])} -> {sorted(map(int, pdg[direct]))}; used {sorted(map(int, pdg[mc]))}"


def pinned_pythia_channels(path):
    # ParticleData.xml has multiple top-level tags (Pythia's XML-like format).
    import re
    import xml.etree.ElementTree as ET

    text = path.read_text()

    def modes(pdg, match):
        block = re.search(rf'<particle id="{pdg}"\s.*?</particle>', text, re.S).group()
        return [{"bf": float(c.attrib["bRatio"]), "mode": int(c.attrib["onMode"]), "products": c.attrib["products"]}
                for c in ET.fromstring(block).findall("channel") if match(c.attrib["products"].split())]

    return {"particle_table": str(path), "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "Bd_including_photon": modes(511, lambda p: "22" in p),
            "Bs_including_photon": modes(531, lambda p: "22" in p),
            "Kstar_to_Kplus_piminus": modes(313, lambda p: set(p) == {"321", "-211"})}


def archived_input_map(archive, training, status):
    job_inputs = {}
    for chunk in range(training["inputs"]["zbb_chunks"][1] + 1):
        path = status / f"zbb_chunk{chunk}.json"
        job = json.loads(path.read_text())
        if job["state"] == "done":
            # The frozen launch uses one file per job. Use physical path, not host aliases.
            job_inputs[job["staged"][0]] = "/eos/" + job["command"].split()[-1].split("/eos/", 1)[1]
    if len(job_inputs) != archive["files"] or len(set(job_inputs.values())) != len(job_inputs):
        raise ValueError("archived job count or physical-file uniqueness mismatch")
    return job_inputs


def run(archive, training, reference, status, check_events):
    records = archive["records"]
    job_inputs = archived_input_map(archive, training, status)
    if not all(split_test(training["seed"], r["file"], r["event_entry"]) for r in records):
        raise ValueError("survivor archive includes events outside the test partition")
    selected = winners(records, job_inputs)
    signal = [item for item in selected.items() if item[1]["class"] == "signal"]
    signal.sort(key=lambda item: item[0])
    # Evenly spaced ranks through the selected-event roster, not a rate sample.
    roster = [signal[i] for i in np.linspace(0, len(signal) - 1, check_events, dtype=int)]
    with ThreadPoolExecutor(max_workers=6) as executor:
        checks = Counter(executor.map(raw_check, roster))
    generated = archive["events_processed"] * 0.25 * 2 * reference["published_fcc_benchmark"]["f_d"]
    bf = reference["branching_fractions"]["bd_kstar_gamma"]["value"]
    daughter = reference["branching_fractions"]["kstar0_charged_kpi"]["value"]
    expected = generated * bf * daughter
    any_signal = {(job_inputs[r["file"]], r["central_entry"]) for r in records if r["class"] == "signal"}
    raw_candidates = sum(r["class"] == "signal" for r in records)
    pythia = pinned_pythia_channels(PYTHIA_DATA)
    exclusive_bf = next(c["bf"] for c in pythia["Bd_including_photon"] if c["products"] == "313 22")
    pythia["expected_generated_visible_decays_at_nominal_fd"] = (
        generated * exclusive_bf * pythia["Kstar_to_Kplus_piminus"][0]["bf"])
    return {
        "scope": "Archived central test slice; the 25% split is an expected exposure, not an exact count. Strict raw rechecks are a selected sample, not a measurement of generator rate. No normalisation correction derived from these counts.",
        "source_archive": str(ARCHIVE), "training_summary": str(TRAINING), "files": len(job_inputs),
        "unique_inputs": len(set(job_inputs.values())), "entries_pre_split": archive["events_processed"],
        "test_exposure_expected": archive["events_processed"] * 0.25,
        "truth_matched_candidates": raw_candidates, "events_with_any_truth_matched_candidate": len(any_signal),
        "selected_events": len(selected), "truth_matched_winners": len(signal), "fit_background_winners": len(selected) - len(signal),
        "checked_truth_winner_chains": checks, "bd_to_kstar_gamma_bf": bf, "charged_daughter_bf": daughter,
        "central_production": {
            "key": "winter2023/IDEA/p8_ee_Zbb_ecm91", "pinned_pythia": "8.306",
            "public_card": "https://raw.githubusercontent.com/HEP-FCC/FCC-config/winter2023/FCCee/Generator/Pythia8/p8_ee_Zbb_ecm91.cmd",
            "submission": "https://github.com/HEP-FCC/EventProducer/blob/24702b74aa9c6f2f11aeeaace07f0ba840574f31/bin/send_p8.py",
            "card_caveat": "Public card and campaign pin, not a per-file generator census.",
            **pythia,
        },
        "fragmentation_fraction_assumption": reference["published_fcc_benchmark"]["f_d"],
        "expected_generated_visible_decays_no_selection": expected,
        "raw_candidate_to_expected_generated_ratio": raw_candidates / expected,
        "truth_winner_to_expected_generated_ratio": len(signal) / expected,
        "bd_bf_implied_at_unit_eff_if_generator_is_inclusive": len(signal) / (generated * daughter),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--status", type=Path, default=REPO / STATUS)
    p.add_argument("--check-events", type=int, default=24, choices=range(1, 101), metavar="1..100")
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    a, t, r = (json.loads((REPO / f).read_text()) for f in (ARCHIVE, TRAINING, REFERENCE))
    payload = run(a, t, r, args.status, args.check_events)
    args.out.write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    main()
