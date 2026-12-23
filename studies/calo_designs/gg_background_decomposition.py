#!/usr/bin/env python3
"""Truth-label the inclusive Z -> qqbar candidates for the gamma gamma fit.

The candidate building and BDT selection are unchanged from the frozen reach
study.  This module only attaches a post-reconstruction truth class to each
cached candidate, using the photon parent PDG stored by Stage 1.  It does not
cut on truth and does not replace the frozen likelihood.

Output classes are deliberately coarse enough to be normalisable:
direct_bb, pi0pi0, pi0eta, etaeta, neutral_other, radiative_b_neutral,
radiative_b_other, charm_neutral, charm_combinatorial, light_combinatorial,
b_combinatorial, misid_or_unmatched, other.
"""

import argparse
import glob
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
CACHE = Path("/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet")
FROZEN = REPO / "docs/data/gg_sm_reach_20261210.json"
DEFAULT_OUT = REPO / "docs/data/gg_background_decomposition_20261212.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_background_decomposition_20261212.png"
XRD = "root://eoslhcb.cern.ch/"
V1MAIN = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
MODEL = "/tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg"
_BST = None
SCORE_CUTS = [0.05, 0.4, 0.9, 0.9999]
WINDOWS = {
    "fit": (4.6, 6.0),
    "B0": (5.179, 5.379),
    "Bs": (5.267, 5.467),
    "low_sideband": (4.4, 4.6),
    "high_sideband": (6.0, 6.2),
}
CLASSES = [
    "direct_bb",
    "pi0pi0",
    "pi0eta",
    "etaeta",
    "neutral_other",
    "radiative_b_neutral",
    "radiative_b_other",
    "charm_neutral",
    "charm_combinatorial",
    "light_combinatorial",
    "b_combinatorial",
    "misid_or_unmatched",
    "other",
]
B_HADRONS = {511, 521, 531, 541, 5122, 5112, 5222, 5132, 5232, 5332, 5142, 5242}
CHARM_HADRONS = {411, 421, 431, 4122, 4132, 4232, 4332, 4222, 4322, 4112, 4212}
NEUTRAL = {111, 221, 223, 331, 310, 130, 321, 211, 213}
LIGHT = set(range(1, 9)) | {11, 13, 15, 22}


def _origin(pdg):
    ap = np.abs(np.asarray(pdg, dtype=np.int64))
    out = np.full(len(ap), "other", dtype=object)
    out[np.isin(ap, [111])] = "pi0"
    out[np.isin(ap, [221])] = "eta"
    out[np.isin(ap, list(NEUTRAL - {111, 221}))] = "neutral"
    out[np.isin(ap, list(B_HADRONS))] = "b"
    out[np.isin(ap, list(CHARM_HADRONS))] = "charm"
    out[np.isin(ap, list(LIGHT))] = "light"
    out[ap == 0] = "unknown"
    return out


def classify(parent1, parent2, matched1, matched2, grandparent1=None, grandparent2=None):
    """Return one post-reconstruction truth class per candidate.

    ``pi0pi0``/``pi0eta``/``etaeta``/``neutral_other`` mean a neutral pair
    whose photon ancestors include a b hadron (the feed-down definition).
    Neutral pairs from light or charm ancestry fall through to the
    combinatorial classes.  Immediate-parent B photons are ``direct_bb``.
    """
    p1, p2 = np.asarray(parent1), np.asarray(parent2)
    m1, m2 = np.asarray(matched1), np.asarray(matched2)
    g1 = np.zeros(len(p1), dtype=np.int64) if grandparent1 is None else np.asarray(grandparent1)
    g2 = np.zeros(len(p2), dtype=np.int64) if grandparent2 is None else np.asarray(grandparent2)
    o1, o2 = _origin(p1), _origin(p2)
    og1, og2 = _origin(g1), _origin(g2)
    n = len(p1)
    cls = np.full(n, "other", dtype=object)
    neutral1 = np.isin(o1, ["pi0", "eta", "neutral"])
    neutral2 = np.isin(o2, ["pi0", "eta", "neutral"])
    # One photon's decay chain reaches a b hadron either directly or through
    # a pi0/eta mother; the same for charm and light.
    b1 = (o1 == "b") | (og1 == "b")
    b2 = (o2 == "b") | (og2 == "b")
    c1 = (o1 == "charm") | (og1 == "charm")
    c2 = (o2 == "charm") | (og2 == "charm")
    light1 = (o1 == "light") | (og1 == "light")
    light2 = (o2 == "light") | (og2 == "light")
    direct = (o1 == "b") & (o2 == "b")
    feed = b1 & b2

    mis = (m1 == 0) | (m2 == 0)
    cls[feed & (o1 == "pi0") & (o2 == "pi0")] = "pi0pi0"
    cls[feed & (((o1 == "pi0") & (o2 == "eta")) | ((o1 == "eta") & (o2 == "pi0")))] = "pi0eta"
    cls[feed & (o1 == "eta") & (o2 == "eta")] = "etaeta"
    cls[feed & neutral1 & neutral2 & ~np.isin(cls, ["pi0pi0", "pi0eta", "etaeta"])] = "neutral_other"
    cls[direct] = "direct_bb"
    feed_neutral = ["pi0pi0", "pi0eta", "etaeta", "neutral_other"]
    cls[((b1 & neutral2) | (b2 & neutral1)) & ~direct & ~np.isin(cls, feed_neutral)] = "radiative_b_neutral"
    cls[((b1 & ~neutral2) | (b2 & ~neutral1)) & ~(b1 & b2) & ~direct & ~np.isin(cls, ["radiative_b_neutral"] + feed_neutral)] = "radiative_b_other"
    cls[(c1 & neutral2) | (c2 & neutral1)] = "charm_neutral"
    cls[(c1 | c2) & ~np.isin(cls, ["charm_neutral", "direct_bb", "radiative_b_neutral", "radiative_b_other"])] = "charm_combinatorial"
    cls[((b1 | b2) & ~np.isin(cls, ["direct_bb", "radiative_b_neutral", "radiative_b_other", "pi0pi0", "pi0eta", "etaeta", "neutral_other"]))] = "b_combinatorial"
    cls[(light1 | light2) & ~np.isin(cls, ["direct_bb", "radiative_b_neutral", "radiative_b_other", "charm_neutral", "charm_combinatorial", "b_combinatorial"])] = "light_combinatorial"
    cls[mis] = "misid_or_unmatched"
    return cls


def staged_paths():
    """Map (cache kind, sample, basename) to the Stage-1 ROOT path."""
    out = {}
    for study, kind in [("zqq_v5_gg", "zqq"), ("zbb_v5_mva_gg", "zbb_slice"), ("zbb_v5_bdt_gg", "zbb_soft")]:
        for f in glob.glob(str(REPO / f"work/condor_tasks/{study}/stage1/status/*.json")):
            s = json.load(open(f))
            if s.get("state") != "done" or not s.get("staged"):
                continue
            p = s["staged"][0]
            sample = Path(f).stem.rsplit("_chunk", 1)[0]
            out[(kind, sample, Path(p).name)] = p
    return out


def _truth_keys(path, sample, kind):
    """Read one Stage-1 tree and return filtered truth rows keyed by (event, rank)."""
    import awkward as ak
    import uproot

    with uproot.open(XRD + path) as f:
        t = f["events"]
        keys = set(t.keys())
        cols = ["gg_mass", "gg_photon1_parent_pdg", "gg_photon2_parent_pdg",
                "gg_photon1_matched", "gg_photon2_matched",
                "gg_photon1_index", "gg_photon2_index",
                "reco_mc_parent_pdg", "reco_mc_grandparent_pdg"] + [f"gg_mass_calo_{d}" for d in V1MAIN]
        if "gg_bdt_score" in keys:
            cols.append("gg_bdt_score")
        a = t.arrays(cols)
        if "gg_bdt_score" not in keys:
            # zbb_v5_mva_gg stores features, not the score; reproduce the
            # frozen model exactly, as the frozen collector did for this kind.
            import xgboost as xgb
            global _BST
            feats = json.loads((Path(MODEL) / "training_summary.json").read_text())["features"]
            fa = t.arrays(feats)
            X = np.column_stack([ak.to_numpy(ak.flatten(fa[c])).astype(np.float32) for c in feats])
            X[~np.isfinite(X)] = -999.0
            if _BST is None:
                _BST = xgb.Booster(); _BST.load_model(str(Path(MODEL) / "model.json"))
            score = _BST.predict(xgb.DMatrix(X))
        else:
            score = ak.to_numpy(ak.flatten(a.gg_bdt_score)).astype(float)
    n = ak.to_numpy(ak.num(a.gg_mass)).astype(np.int64)
    mass = ak.to_numpy(ak.flatten(a.gg_mass)).astype(float)
    ms = np.column_stack([mass] + [ak.to_numpy(ak.flatten(a[f"gg_mass_calo_{d}"])).astype(float) for d in V1MAIN])
    keep = (score > 0.05)
    ev = np.repeat(np.arange(len(n), dtype=np.int64), n)
    slot = np.concatenate([np.arange(x, dtype=np.int64) for x in n]) if len(n) else np.array([], dtype=np.int64)
    p1 = ak.to_numpy(ak.flatten(a.gg_photon1_parent_pdg)).astype(np.int64)
    p2 = ak.to_numpy(ak.flatten(a.gg_photon2_parent_pdg)).astype(np.int64)
    m1 = ak.to_numpy(ak.flatten(a.gg_photon1_matched)).astype(np.int64)
    m2 = ak.to_numpy(ak.flatten(a.gg_photon2_matched)).astype(np.int64)
    # The immediate parent PDG is already per candidate.  The grandparent is
    # stored per reconstructed particle, so gather it through the photon
    # reco index; this distinguishes B -> pi0 feed-down from light-flavour
    # pi0 pairs, which the parent PDG alone cannot do.
    i1 = ak.to_numpy(ak.flatten(a.gg_photon1_index)).astype(np.int64)
    i2 = ak.to_numpy(ak.flatten(a.gg_photon2_index)).astype(np.int64)
    recopar = ak.to_numpy(ak.flatten(a.reco_mc_parent_pdg)).astype(np.int64)
    recogp = ak.to_numpy(ak.flatten(a.reco_mc_grandparent_pdg)).astype(np.int64)
    nrec = ak.to_numpy(ak.num(a.reco_mc_parent_pdg)).astype(np.int64)
    rstart = np.concatenate([[0], np.cumsum(nrec)])
    ev_c = np.repeat(np.arange(len(n), dtype=np.int64), n)
    def gather(arr, idx):
        out = np.zeros(len(idx), dtype=np.int64)
        good = (idx >= 0) & (idx < nrec[ev_c])
        pos = rstart[ev_c[good]] + idx[good]
        out[good] = arr[pos]
        return out
    gp1 = gather(recogp, i1)
    gp2 = gather(recogp, i2)
    d = pd.DataFrame({"event": ev[keep], "slot": slot[keep], "score_truth": score[keep], "mass_truth": mass[keep]})
    d["class"] = classify(p1[keep], p2[keep], m1[keep], m2[keep], gp1[keep], gp2[keep])
    d["p1"], d["p2"], d["m1"], d["m2"] = p1[keep], p2[keep], m1[keep], m2[keep]
    d["g1"], d["g2"] = gp1[keep], gp2[keep]
    d["sample"] = sample
    d["kind"] = kind
    d["file"] = Path(path).name
    d["rank"] = d.groupby(["sample", "kind", "file", "event"], sort=False).cumcount()
    return d


def _worker(arg):
    path, sample, kind = arg
    return _truth_keys(path, sample, kind)


def build(args):
    frozen = json.loads((FROZEN).read_text())
    inputs = frozen["inputs"]
    w_soft = inputs["zbb_weight_per_candidate"]
    weights = {"zbb": w_soft, **inputs["zqq_weight_per_candidate"]}
    generated = {"zbb": inputs["zbb_effective_events"], **inputs["zqq_effective_events"]}
    mass_cols = [f"mass_{d}" for d in V1MAIN]
    cache = pd.read_parquet(args.cands, columns=["score", "event", "mass_nominal", "kind", "sample", "file"] + mass_cols)
    cache = cache[cache.kind.isin(["zqq", "zbb_slice", "zbb_soft"])].copy()
    cache = cache[cache.score > 0.05].copy()
    if args.max_files:
        keep_files = sorted(cache.groupby(["kind", "sample", "file"]).size().index)[:args.max_files]
        cache = cache.set_index(["kind", "sample", "file"]).loc[keep_files].reset_index()
    paths = staged_paths()
    groups = list(cache.groupby(["kind", "sample", "file"], sort=False))
    jobs = []
    for (kind, sample, fname), g in groups:
        key = (kind, sample, fname)
        if key not in paths:
            raise KeyError(f"no Stage-1 path for {key}")
        jobs.append((paths[key], sample, kind))
    print(f"{len(jobs)} files, {len(cache)} cached candidates", flush=True)
    truth = []
    with ProcessPoolExecutor(args.workers) as ex:
        for i, d in enumerate(ex.map(_worker, jobs, chunksize=1)):
            truth.append(d)
            if i % 100 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
    truth = pd.concat(truth, ignore_index=True)
    # Match on the stored candidate values, not on row ranks: the cache and a
    # regenerated tree can disagree in low-score candidate order.  Exact
    # (event, mass, score) keys make the truth attachment auditable; a stale
    # cache row with no truth match is kept and flagged, never silently
    # relabelled as a physical class.
    keycols = ["kind", "sample", "file", "event", "mass_key", "score_key"]
    truth["mass_key"] = truth["mass_truth"].astype(float).round(6)
    truth["score_key"] = truth["score_truth"].astype(float).round(7)
    cache["mass_key"] = cache["mass_nominal"].astype(float).round(6)
    cache["score_key"] = cache["score"].astype(float).round(7)
    truth = truth.drop_duplicates(keycols)
    merged = cache.merge(truth[keycols + ["class", "p1", "p2", "g1", "g2", "m1", "m2", "score_truth", "mass_truth"]],
                         on=keycols, how="left", suffixes=("", "_truth"), validate="one_to_one")
    missing = int(merged["class"].isna().sum())
    merged["class"] = merged["class"].fillna("other")
    # The frozen Zbb cache mixes zbb_slice (weight factor of the reach file) and zbb_soft
    # (weight w_soft).  A single per-sample weight would bias the Zbb yield.
    wrow = np.full(len(merged), np.nan, dtype=float)
    for sample, sg in merged.groupby("sample", sort=False):
        idx = sg.index
        if sample == "zbb":
            wrow[merged.index.get_indexer(idx)] = np.where(sg["kind"] == "zbb_slice",
                                                               inputs.get("zbb_slice_weight_factor", 4.0) * w_soft, w_soft)
        else:
            if sample not in weights:
                raise KeyError(f"no frozen weight for {sample}")
            wrow[merged.index.get_indexer(idx)] = weights[sample]
    merged["w"] = wrow
    matched = merged[merged["class"] != "other"]
    score_diff = float(np.nanmax(np.abs(matched["score"] - matched["score_truth"]))) if len(matched) else 0.0
    mass_diff = float(np.nanmax(np.abs(matched["mass_nominal"] - matched["mass_truth"]))) if len(matched) else 0.0

    out = {
        "schema_version": 1,
        "name": "gg_background_decomposition_20261212",
        "status": "truth_decomposition_of_inclusive_candidates_not_yet_likelihood_input",
        "inputs": {
            "cache": str(args.cands), "frozen": str(FROZEN), "files": len(jobs),
            "cache_rows": int(len(cache)), "workers": args.workers,
        },
        "join_audit": {
            "cache_rows": int(len(cache)), "truth_rows": int(len(truth)), "matched_rows": int(len(merged)),
            "missing_rows": missing, "stale_cache_fraction": missing / max(len(merged), 1),
            "max_abs_score_difference": score_diff, "max_abs_mass_difference": mass_diff,
        },
        "windows": {k: list(v) for k, v in WINDOWS.items()},
        "score_cuts": SCORE_CUTS,
        "classes": CLASSES,
        "weights_per_candidate": weights,
        "effective_events": generated,
        "by_sample": {},
        "limitations": [
            "The cache is already preselected at score > 0.05 and to the fit-neighbourhood mass range; raw counts are not full generated-event efficiencies.",
            "Truth is attached after candidate construction and is never used as a selection.",
            "The classification is based on the immediate matched-photon parent PDG; it does not distinguish two b hadrons in one event or a conversion with an ambiguous parent.",
            "The expected yields use the frozen per-candidate MC weights; they are not a new fit or a control-region measurement.",
            "A zero raw count is an MC-statistics statement, not a physical zero; the 95% upper entry is the usual Poisson bound.",
        ],
    }
    for sample, sg in merged.groupby("sample", sort=False):
        weight = weights.get(sample, 0.0)
        samp = {}
        for win, (lo, hi) in WINDOWS.items():
            sw = sg[(sg.mass_nominal >= lo) & (sg.mass_nominal <= hi)]
            samp[win] = {}
            for cut in SCORE_CUTS:
                sc = sw[sw.score >= cut]
                entries = {}
                total = int(len(sc))
                for cls in CLASSES:
                    rows = sc[sc["class"] == cls]
                    n = int(len(rows))
                    expected = float(rows["w"].sum())
                    mcstat = float(np.sqrt(np.sum(rows["w"].to_numpy() ** 2)))
                    wmax = float(rows["w"].max()) if n else float(sw["w"].max()) if len(sw) else 0.0
                    upper = 0.5 * (math.sqrt(2.0 * (n + 1.0)) + 1.96) ** 2 * wmax if n == 0 else expected + 1.96 * mcstat + wmax
                    entries[cls] = {
                        "raw_candidates": n,
                        "expected_yield": expected,
                        "mc_stat_error": mcstat,
                        "expected_yield_95cl_upper": upper,
                        "fraction_of_selected": (n / total) if total else 0.0,
                    }
                samp[win][str(cut)] = {"raw_candidates": total, "classes": entries}
        samp["generated_events"] = generated.get(sample)
        samp["weight_per_candidate"] = weight
        samp["cache_rows"] = int(len(sg))
        out["by_sample"][sample] = samp
    # Aggregate classes across flavours at the fit window for the page.
    agg = {}
    for cut in SCORE_CUTS:
        entries = {cls: {"raw_candidates": 0, "expected_yield": 0.0, "mc_stat_error": 0.0,
                         "expected_yield_95cl_upper": 0.0} for cls in CLASSES}
        for sample, sg in merged.groupby("sample", sort=False):
            sc = sg[(sg.mass_nominal >= 4.6) & (sg.mass_nominal <= 6.0) & (sg.score >= cut)]
            for cls in CLASSES:
                rows = sc[sc["class"] == cls]
                n = int(len(rows))
                entries[cls]["raw_candidates"] += n
                entries[cls]["expected_yield"] += float(rows["w"].sum())
                entries[cls]["mc_stat_error"] += float(np.sum(rows["w"].to_numpy() ** 2))
                wmax = float(rows["w"].max()) if n else 0.0
                entries[cls]["expected_yield_95cl_upper"] += (0.5 * (math.sqrt(2.0 * (n + 1.0)) + 1.96) ** 2 * wmax) if n == 0 else (float(rows["w"].sum()) + 1.96 * float(np.sqrt(np.sum(rows["w"].to_numpy() ** 2))) + wmax)
        for cls in CLASSES:
            entries[cls]["mc_stat_error"] = math.sqrt(entries[cls]["mc_stat_error"])
        agg[str(cut)] = entries
    out["aggregate_fit"] = agg
    return out, merged


def plot(merged, figpath):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    weights = {"zbb": 2218.0093790202422, "zcc": 14446.689105268988, "zss": 18771.24437085778, "zud": 32755.15007498561}
    sel = merged[(merged.mass_nominal >= 4.6) & (merged.mass_nominal <= 6.0) & (merged.score >= 0.4)]
    samples = ["zbb", "zcc", "zss", "zud"]
    classes = [c for c in CLASSES if (sel["class"] == c).any()]
    fig, ax = plt.subplots(figsize=(11, 5.5))
    x = np.arange(len(samples))
    bottom = np.zeros(len(samples))
    colors = plt.cm.tab20(np.linspace(0, 1, len(classes)))
    for cls, color in zip(classes, colors):
        vals = np.array([float(sel[(sel["sample"] == s) & (sel["class"] == cls)]["w"].sum()) for s in samples])
        ax.bar(x, vals, bottom=bottom, label=cls.replace("_", " "), color=color)
        bottom += vals
    ax.set_xticks(x); ax.set_xticklabels(samples)
    ax.set_ylabel("Expected candidates / 4.6–6.0 GeV (BDT ≥ 0.4)")
    ax.set_yscale("log")
    ax.set_title("Truth decomposition of inclusive Z→qq̄ candidates")
    ax.legend(fontsize=7, ncol=2, frameon=False)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(figpath, dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cands", type=Path, default=CACHE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--fig", type=Path, default=DEFAULT_FIG)
    ap.add_argument("--workers", type=int, default=min(16, os.cpu_count() or 4))
    ap.add_argument("--max-files", type=int, default=0, help="bounded validation only; 0 = all")
    args = ap.parse_args()
    out, merged = build(args)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1) + "\n")
    if args.fig:
        args.fig.parent.mkdir(parents=True, exist_ok=True)
        plot(merged, args.fig)
    print(f"wrote {args.out} and {args.fig}")
    for s, d in out["by_sample"].items():
        print(s, "rows", d["cache_rows"], "fit@0.4", d["fit"]["0.4"]["raw_candidates"])
    print("aggregate fit @0.4", {k: v["expected_yield"] for k, v in out["aggregate_fit"]["0.4"].items() if v["expected_yield"]})


if __name__ == "__main__":
    main()
