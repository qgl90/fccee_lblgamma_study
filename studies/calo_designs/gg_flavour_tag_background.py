#!/usr/bin/env python3
"""Measure the frozen b-tag variables on inclusive Z -> qqbar candidates.

The b-tag is not a truth cut: ``gg_ft_B_other`` and ``gg_ft_B_associated`` are
Stage-1 flavour-tag scores computed from the reco jets.  This module attaches
them to the frozen candidate cache and measures, per Z flavour and per signal
sample, the fraction surviving a tag threshold after the frozen BDT and mass
selection.  It does not refit the reach; the separate ``gg_btag_reach.py``
applies these efficiencies to the frozen templates as a named scenario.

The key output is the Z -> uu/dd background reduction: the light-flavour
candidates dominate the frozen Z background and should be strongly rejected
by a b-jet tag, while the B0/Bs signal and Zbb candidates retain a b hadron in
the other hemisphere.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import gg_background_decomposition as bg1

REPO = Path(__file__).resolve().parents[2]
CACHE = bg1.CACHE
FROZEN = bg1.FROZEN
SIGNAL_ROOT = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/sig_v5_calo_v3_gg/stage1")
DEFAULT_OUT = REPO / "docs/data/gg_flavour_tag_background_20261212.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_flavour_tag_background_20261212.png"
DESIGNS = ["nominal", *bg1.V1MAIN]
TAGS = ("gg_ft_B_other", "gg_ft_B_associated")
THRESHOLDS = (0.1, 0.2, 0.3, 0.5, 0.8)
CUTS = (0.4, 0.9, 0.999, 0.9999, 0.99995)
MASS = (4.6, 6.0)


def _open(path):
    p = str(path)
    if p.startswith("/eos/"):
        return bg1.XRD + p
    return p


def _read_group(arg):
    path, group = arg
    import awkward as ak
    import uproot

    with uproot.open(_open(path)) as f:
        t = f["events"]
        keys = set(t.keys())
        need = ["gg_mass"] + [x for x in TAGS if x in keys]
        if len(need) < 3:
            raise KeyError(f"{path}: missing b-tag branches; available={sorted(k for k in keys if 'ft_' in k)}")
        arr = t.arrays(need)
        n = ak.to_numpy(ak.num(arr.gg_mass)).astype(np.int64)
        mass = ak.to_numpy(ak.flatten(arr.gg_mass)).astype(float)
    ev = np.repeat(np.arange(len(n), dtype=np.int64), n)
    slot = np.concatenate([np.arange(x, dtype=np.int64) for x in n]) if len(n) else np.array([], dtype=np.int64)
    tree = pd.DataFrame({"event": ev, "slot": slot, "mass": mass})
    for tag in TAGS:
        tree[tag] = ak.to_numpy(ak.flatten(arr[tag])).astype(float) if tag in arr.fields else np.nan
    g = group.copy()
    g["mass_key"] = g["mass_nominal"].astype(float).round(6)
    tree["mass_key"] = tree["mass"].astype(float).round(6)
    # Mass is the physical candidate key; if two candidates in one event have
    # identical rounded masses, average their tag scores and report ambiguity.
    dup = int(tree.duplicated(["event", "mass_key"]).sum())
    agg = tree.groupby(["event", "mass_key"], as_index=False).agg(
        **{tag: (tag, "mean") for tag in TAGS}, n_mass_duplicates=("slot", "size"))
    out = g.merge(agg, on=["event", "mass_key"], how="left", validate="many_to_one")
    if out[[*TAGS]].isna().any().any():
        bad = int(out[[*TAGS]].isna().any(axis=1).sum())
        raise RuntimeError(f"{path}: {bad} cache rows have no tree tag match")
    out["tag_ambiguous"] = (out["n_mass_duplicates"] > 1).astype(int)
    return out.drop(columns=["mass_key"])


def _paths_for_groups(cache):
    paths = bg1.staged_paths()
    jobs = []
    for (kind, sample, fname), g in cache.groupby(["kind", "sample", "file"], sort=False):
        if kind == "signal":
            p = SIGNAL_ROOT / sample / fname
        else:
            p = paths[(kind, sample, fname)]
        jobs.append((p, g[["cache_index", "event", "mass_nominal", "score", "kind", "sample", "file", "truth"]
                          + [f"mass_{d}" for d in bg1.V1MAIN]]))
    return jobs


def _weights(frozen):
    inp = frozen["inputs"]
    return {"zbb_slice": 4.0 * inp["zbb_weight_per_candidate"],
            "zbb_soft": inp["zbb_weight_per_candidate"],
            **inp["zqq_weight_per_candidate"]}


def build(args):
    frozen = json.loads(FROZEN.read_text())
    weights = _weights(frozen)
    mass_cols = [f"mass_{d}" for d in bg1.V1MAIN]
    cache = pd.read_parquet(args.cands, columns=["score", "event", "mass_nominal", "kind", "sample", "file", "truth"] + mass_cols)
    cache = cache[cache.kind.isin(["signal", "zqq", "zbb_slice", "zbb_soft"])].copy()
    cache = cache[cache.score > 0.05].copy().reset_index(drop=True)
    cache["cache_index"] = np.arange(len(cache), dtype=np.int64)
    jobs = _paths_for_groups(cache)
    print(f"{len(cache)} cache rows, {len(jobs)} files", flush=True)
    frames = []
    with ProcessPoolExecutor(args.workers) as ex:
        for i, d in enumerate(ex.map(_read_group, jobs, chunksize=1)):
            frames.append(d)
            if i % 100 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
    tagged = pd.concat(frames, ignore_index=True).sort_values("cache_index")
    if len(tagged) != len(cache):
        raise RuntimeError("tag join changed the cache row count")

    out = {
        "schema_version": 1,
        "name": "gg_flavour_tag_background_20261212",
        "status": "btag_efficiency_measurement_not_frozen_reach",
        "inputs": {"cache": str(args.cands), "frozen": str(FROZEN), "files": len(jobs),
                   "cache_rows": int(len(cache)), "workers": args.workers},
        "tags": list(TAGS),
        "thresholds_gt": list(THRESHOLDS),
        "bdt_cuts": list(CUTS),
        "mass_range_gev": list(MASS),
        "weights_per_candidate": weights,
        "tag_ambiguous_rows": int(tagged["tag_ambiguous"].sum()),
        "by_design_cut": {},
        "limitations": [
            "Tag scores are applied after candidate construction; no truth is used in the tag.",
            "The b-tag is a Stage-1 reco quantity; this is not a regenerated Delphes sample with a different detector.",
            "The frozen templates and shapes are unchanged; gg_btag_reach.py scales yields only.",
            "Candidate-level tag efficiencies are used for the Z background; signal efficiencies are unique-event efficiencies.",
            "The 100k trees are the frozen v5/v3 campaigns; tag score calibration and data/MC scale factors do not exist.",
        ],
    }
    for design in DESIGNS:
        mcol = "mass_nominal" if design == "nominal" else f"mass_{design}"
        if mcol not in tagged:
            continue
        out["by_design_cut"][design] = {}
        for cut in CUTS:
            base = tagged[(tagged.score > cut) & (tagged[mcol] > MASS[0]) & (tagged[mcol] < MASS[1])]
            # Frozen Z flavours and the fit range are defined with mass_nominal;
            # only signal and the pi0pi0 template use the design mass.
            base_z = tagged[(tagged.score > cut) & (tagged.mass_nominal > MASS[0]) & (tagged.mass_nominal < MASS[1])]
            block = {"signal": {}, "background": {}, "pi0pi0": {}}
            for sample in ("bd2gammagamma", "bs2gammagamma"):
                s = base[(base["sample"] == sample) & (base.truth == 1)]
                ne = s.groupby(["file", "event"]).ngroups
                block["signal"][sample] = {
                    "events_before": int(ne),
                    "eff": {str(t): float(s[s.gg_ft_B_other > t].groupby(["file", "event"]).ngroups / ne) if ne else 0.0
                            for t in THRESHOLDS},
                    "eff_associated": {str(t): float(s[s.gg_ft_B_associated > t].groupby(["file", "event"]).ngroups / ne) if ne else 0.0
                                       for t in THRESHOLDS},
                }
            for fl in ("zbb", "zcc", "zss", "zud"):
                f = base_z[base_z["sample"] == fl]
                w = np.where(f["sample"].to_numpy() == "zbb",
                             np.where(f["kind"].to_numpy() == "zbb_slice", 4.0 * weights["zbb_soft"], weights["zbb_soft"]),
                             np.array([weights.get(s, 0.0) for s in f["sample"]], dtype=float))
                denom = float(w.sum())
                block["background"][fl] = {
                    "rows_before": int(len(f)), "expected_before": denom,
                    "eff_other": {str(t): float((w[f.gg_ft_B_other.to_numpy() > t]).sum() / denom) if denom else 0.0
                                  for t in THRESHOLDS},
                    "eff_associated": {str(t): float((w[f.gg_ft_B_associated.to_numpy() > t]).sum() / denom) if denom else 0.0
                                       for t in THRESHOLDS},
                }
            p = base[base["sample"] == "bd2pi0pi0"]
            pe = p.groupby(["file", "event"]).ngroups
            block["pi0pi0"] = {"events_before": int(pe),
                               "eff_other": {str(t): float(p[p.gg_ft_B_other > t].groupby(["file", "event"]).ngroups / pe) if pe else 0.0
                                             for t in THRESHOLDS}}
            out["by_design_cut"][design][str(cut)] = block
    return out, tagged


def plot(out, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    cut = "0.4"
    for fl, color in (("zud", "C3"), ("zcc", "C1"), ("zss", "C2"), ("zbb", "C0")):
        b = out["by_design_cut"]["nominal"][cut]["background"][fl]
        ax[0].plot(THRESHOLDS, [b["eff_other"][str(t)] for t in THRESHOLDS], "o-", label=fl, color=color)
    for s, color in (("bd2gammagamma", "k"), ("bs2gammagamma", "grey")):
        b = out["by_design_cut"]["nominal"][cut]["signal"][s]
        ax[0].plot(THRESHOLDS, [b["eff"][str(t)] for t in THRESHOLDS], "s--", label=s, color=color)
    ax[0].set_yscale("log"); ax[0].set_xlabel("tag threshold on gg_ft_B_other")
    ax[0].set_ylabel("fraction surviving")
    ax[0].set_title("Nominal mass, BDT > 0.4")
    ax[0].grid(alpha=0.25); ax[0].legend(fontsize=7)
    for design in ("nominal", "idea_crystal", "best"):
        if design not in out["by_design_cut"]:
            continue
        b = out["by_design_cut"][design][cut]["background"]["zud"]
        ax[1].plot(THRESHOLDS, [b["eff_other"][str(t)] for t in THRESHOLDS], "o-", label=f"Zud {design}")
    ax[1].set_yscale("log"); ax[1].set_xlabel("tag threshold on gg_ft_B_other")
    ax[1].set_ylabel("Zud fraction surviving")
    ax[1].set_title("Light-flavour rejection, BDT > 0.4")
    ax[1].grid(alpha=0.25); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cands", type=Path, default=CACHE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--fig", type=Path, default=DEFAULT_FIG)
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    out, tagged = build(a)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    if a.fig:
        a.fig.parent.mkdir(parents=True, exist_ok=True)
        plot(out, a.fig)
    print(f"wrote {a.out} and {a.fig}")
    for cut in CUTS:
        z = out["by_design_cut"].get("nominal", {}).get(str(cut))
        if z:
            print("cut", cut, "Zud eff@0.5", z["background"]["zud"]["eff_other"]["0.5"],
                  "signal B0", z["signal"]["bd2gammagamma"]["eff"]["0.5"])


if __name__ == "__main__":
    main()
