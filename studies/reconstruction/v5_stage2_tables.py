#!/usr/bin/env python3
"""Load v5 Stage-2 BDT-filtered outputs into one-row-per-candidate tables.

Each candidate row carries the physical weight per generated event of its
sample, so a sum of weights is an expected candidate count for N_Z Z decays
that already includes the Stage-1 and Stage-2 efficiencies:

  Z -> q qbar   : N_Z B(Z->qq) / sum(eventsProcessed of the files read)
  signal, PHSP  : N_Z B(Z->bb) 2 f_Lb B(Lb->L gamma) B(L->p pi) / sum(eventsProcessed)
  L eta, L pi0  : N_Z B(Z->bb) 2 f_Lb B(Lb->L P) B(L->p pi) B(P->gamma gamma) / sum(eventsProcessed)

For the samples the BDT was trained on, split_fraction[s] is the fraction of
Stage-1 events with v5_bdt_split == s, recomputed with the training rule from
the per-file Stage-1 event counts. Divide a weight by it to scale one
partition to the full sample. Truth fields are evaluation labels only.
"""
import json
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import pandas as pd
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))

REPO = Path(__file__).resolve().parents[2]
STAGE2 = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007")
SAMPLE_DIRS = {"signal": "signal_physics", "phsp": "signal_phsp", "lambda_eta": "lambda_eta",
               "lambda_pi0": "lambda_pi0", "zbb": "zbb", "zcc": "zcc", "zss": "zss"}
TRAINED = ("signal", "zbb", "zcc", "zss")
BRANCHES = ["lb_mass", "lb_cos_theta_p", "lb_truth_cos_theta_p", "lb_lambda_mass", "lb_energy", "lb_sign", "arm_alpha", "arm_qt",
            "lb_truth_matched", "v5_bdt_score", "v5_bdt_split", "stage1_entry"]
LAMBDA_MASS = 1.115683
PI0_MASS, ETA_MASS = 0.1349768, 0.547862  # as config/lb_offline_selections.json
# Columns derived per candidate in _read; part of the cache key.
DERIVED = ["d_pi0_all", "d_eta_all", "n_partner_all", "photon_parent_pdg", "pair_parent_pdg", "lambda_parent_pdg"]
PAIR_BRANCHES = ["gamma_combo_same_hemi_all_mass", "lb_photon_index", "lb_proton_index", "lb_pion_index",
                 "reco_mc_parent_pdg", "reco_mc_parent_index", "reco_mc_grandparent_pdg"]


def weights_per_generated_event():
    cfg = json.loads((REPO / "config/stage1_v5_weighted_comparison.json").read_text())
    br = cfg["branching_fractions"]
    pseudo = json.loads((REPO / "config/v3_pseudoscalar_branching_scenarios.json").read_text())["modes"]
    base = cfg["N_Z"] * br["Zbb"] * 2. * cfg["f_Lambdab_per_b"] * br["Lambda_to_p_pi"]
    num = {"zbb": cfg["N_Z"] * br["Zbb"], "zcc": cfg["N_Z"] * br["Zcc"], "zss": cfg["N_Z"] * br["Zss"],
           "signal": base * br["Lb_to_Lambda_gamma"], "phsp": base * br["Lb_to_Lambda_gamma"]}
    for name, mode in (("lambda_eta", "eta_physics"), ("lambda_pi0", "pi0_physics")):
        m = pseudo[mode]
        num[name] = base * m["BR_Lambdab_to_Lambda_meson"] * m["BR_meson_to_gamma_gamma"]
    return num, {"stage1_config": cfg, "pseudoscalar_modes": pseudo}


def _read(task):
    """Read one Stage-2 file (runs in a worker process)."""
    path, sample, train_fraction, seed = task
    sidecar = json.loads(Path(str(path) + ".stage2.json").read_text())
    with uproot.open(path) as f:
        a = f["events"].arrays(BRANCHES + PAIR_BRANCHES)
    n = ak.num(a.lb_mass)
    cols = {b: ak.to_numpy(ak.flatten(a[b])) for b in BRANCHES
            if b not in ("v5_bdt_split", "stage1_entry")}
    for b in ("v5_bdt_split", "stage1_entry"):
        cols[b] = np.repeat(ak.to_numpy(a[b]), ak.to_numpy(n))
    cols["candidate_slot"] = ak.to_numpy(ak.flatten(ak.local_index(a.lb_mass)))
    # Same-hemisphere partner photons of the candidate photon (all type-22): nearest
    # |m(gamma gamma) - m_pi0| and |m(gamma gamma) - m_eta|; +inf without partner.
    pairs = a.gamma_combo_same_hemi_all_mass
    pairs = pairs[np.isfinite(pairs) & (pairs >= 0)]
    for name, ref in (("d_pi0_all", PI0_MASS), ("d_eta_all", ETA_MASS)):
        cols[name] = ak.to_numpy(ak.flatten(ak.fill_none(ak.min(abs(pairs - ref), axis=-1), np.inf)))
    cols["n_partner_all"] = ak.to_numpy(ak.flatten(ak.num(pairs, axis=-1)))
    # Truth parent of the chosen photon: evaluation label only.
    cols["photon_parent_pdg"] = ak.to_numpy(ak.flatten(abs(a.reco_mc_parent_pdg[a.lb_photon_index])))
    # |PDG| of the common MC parent of the p and pi tracks (0 if they do not share one):
    # 3122 = genuine Lambda, 310 = genuine K0S. Evaluation label only.
    pp, pip = a.reco_mc_parent_index[a.lb_proton_index], a.reco_mc_parent_index[a.lb_pion_index]
    same = (pp >= 0) & (pp == pip)
    cols["pair_parent_pdg"] = ak.to_numpy(ak.flatten(ak.where(same, abs(a.reco_mc_parent_pdg[a.lb_proton_index]), 0)))
    # |PDG| of the parent of a genuine Lambda pair (5122 direct, 3212 Sigma0, ...); 0 otherwise.
    cols["lambda_parent_pdg"] = ak.to_numpy(ak.flatten(ak.where(
        same & (abs(a.reco_mc_parent_pdg[a.lb_proton_index]) == 3122),
        abs(a.reco_mc_grandparent_pdg[a.lb_proton_index]), 0)))
    frame = pd.DataFrame(cols)
    frame["source_file"] = sidecar["input"]
    split_counts = None
    if sample in TRAINED:
        # Same rule as train_v5_weighted_bdt.add_event_split, over all Stage-1 rows of the file.
        import train_v5_weighted_bdt as train
        rows = pd.DataFrame({"sample": sample, "source_file": sidecar["input"],
                             "event_entry": np.arange(sidecar["stage2_counts"]["events_in"])})
        labels = train.add_event_split(rows, train_fraction, seed)["split"].value_counts()
        split_counts = {code: int(labels.get(name, 0)) for code, name in
                        ((0, "train"), (1, "validation"), (2, "test"))}
    return frame, sidecar, split_counts


def _file_manifest(files):
    return [[str(f), f.stat().st_size, Path(str(f) + ".stage2.json").stat().st_size] for f in files]


def load_sample(sample, stage2_dir=STAGE2, max_files=0, workers=32, cache_dir=None):
    """Load one sample with a process pool; optionally cache it as Parquet.

    The cache is reused only if the list of Stage-2 files and their sizes is
    unchanged, so a rerun after more jobs have finished reloads from EOS.
    """
    files = sorted((Path(stage2_dir) / SAMPLE_DIRS[sample]).glob("*.root"))
    files = [f for f in files if Path(str(f) + ".stage2.json").is_file()][: max_files or None]
    manifest = _file_manifest(files)
    num, _ = weights_per_generated_event()
    if cache_dir is not None:
        cache = Path(cache_dir) / f"{sample}.parquet"
        meta = Path(cache_dir) / f"{sample}.json"
        if cache.is_file() and meta.is_file():
            stored = json.loads(meta.read_text())
            if stored["manifest"] == manifest and stored.get("branches") == BRANCHES + DERIVED:
                frame = pd.read_parquet(cache)   # the weight follows today's rates, not those of the cached run
                frame["weight"] = num[sample] / stored["info"]["events_processed"]
                return frame, stored["info"]
    summary = json.loads((Path(stage2_dir) / "model/training_summary.json").read_text())
    frame, info = load_files(files, sample, num[sample], summary, workers)
    if cache_dir is not None:
        Path(cache_dir).mkdir(parents=True, exist_ok=True)
        frame.to_parquet(cache, index=False)
        meta.write_text(json.dumps({"manifest": manifest, "branches": BRANCHES + DERIVED, "info": info}) + "\n")
    return frame, info


def load_files(files, sample, numerator, summary, workers=8):
    """Load Stage-2 files of one sample; weight = numerator / sum(eventsProcessed).

    `sample` is the Stage-2 label: only the BDT training labels (TRAINED) get the
    event split and split_fraction; any other label uses all events (split -1).
    `summary` is the model's training_summary.json (split seed and fraction).
    """
    tasks = [(f, sample, summary["training_fraction_of_unique_events"], summary["seed"]) for f in files]
    if not tasks:
        raise ValueError(f"no Stage-2 files for {sample}")
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max(1, min(workers, len(tasks)))) as ex:
        parts = list(ex.map(_read, tasks, chunksize=max(1, len(tasks) // (4 * workers))))
    frame = pd.concat([p[0] for p in parts], ignore_index=True)
    sidecars = [p[1] for p in parts]
    processed = sum(s["stage1_counters"]["eventsProcessed"] for s in sidecars)
    info = {"sample": sample, "files": len(files), "events_processed": processed,
            "stage1_events": sum(s["stage2_counts"]["events_in"] for s in sidecars),
            "stage2_events": sum(s["stage2_counts"]["events_out"] for s in sidecars),
            "stage1_candidates": sum(s["stage2_counts"]["candidates_in"] for s in sidecars),
            "stage2_candidates_pass": sum(s["stage2_counts"]["candidates_pass"] for s in sidecars),
            "score_cuts": sorted({s["score_cut"] for s in sidecars})}
    if sample in TRAINED:
        counts = {code: sum(p[2][code] for p in parts) for code in (0, 1, 2)}
        total = sum(counts.values())
        info["split_fraction"] = {str(k): v / total for k, v in counts.items()}
    frame["weight"] = numerator / processed
    frame["sample"] = sample
    return frame, info


def offline_region(frame, lambda_half_window=0.0125, e_min=10.5, mass_range=(4.7, 6.5)):
    return ((frame.lb_energy >= e_min) & ((frame.lb_lambda_mass - LAMBDA_MASS).abs() <= lambda_half_window)
            & frame.lb_mass.between(*mass_range))
