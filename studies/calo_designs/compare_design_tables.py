#!/usr/bin/env python3
"""Validation of a new calorimeter design table against the old one on Stage 1 outputs (truth-matched signal).

Per design present in the outputs: number of truth-matched candidates, median and width (IQR/1.35, as
signal_designs.py) of <prefix>_mass_calo_<design> in 4.5-6.5 GeV, and the nominal Delphes mass.
Expected: the nominal mass and the idea_delphes row agree (unchanged); variant rows move.

Usage: myenv/run python studies/calo_designs/compare_design_tables.py --prefix gg \
          --old '<EOS>/sig_v5_mva_gg/stage1/bd2gammagamma/chunk_0.root' --new '<EOS>/sig_v5_calo_v3_gg_smoke/stage1/bd2gammagamma/*.root'
"""
import argparse
import glob
import json
import re

import awkward as ak
import numpy as np
import uproot

XRD = "root://eoslhcb.cern.ch/"
MASS = {"gg": "gg_mass", "bk": "bk_mass", "bs": "bs_mass", "lb": "lb_mass"}


def stats(m):
    m = m[(m > 4.5) & (m < 6.5)]
    if len(m) < 5:
        return {"n": int(len(m))}
    q1, q2, q3 = np.quantile(m, [0.25, 0.5, 0.75])
    return {"n": int(len(m)), "median_mev": round(1000 * q2, 1), "width_mev": round(1000 * (q3 - q1) / 1.35, 1)}


def load(pattern, prefix, max_events):
    out = {}
    paths = sorted(glob.glob(pattern))
    for p in paths:
        t = uproot.open(XRD + p if p.startswith("/eos") else p)["events"]
        keys = [k for k in t.keys() if re.fullmatch(rf"{prefix}_mass_calo_\w+", k)] + [MASS[prefix], f"{prefix}_truth_matched"]
        cut = None
        if max_events and "input_entry" in t.keys():
            cut = f"input_entry < {max_events}"
        a = t.arrays(keys + (["input_entry"] if cut else []), cut=cut)
        tm = a[f"{prefix}_truth_matched"] == 1
        for k in keys[:-1]:
            out.setdefault(k, []).append(ak.to_numpy(ak.flatten(a[k][tm])))
    return {k: np.concatenate(v) for k, v in out.items()}, len(paths)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True, choices=list(MASS))
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--max-events", type=int, default=0)
    ap.add_argument("--out")
    a = ap.parse_args()
    old, no = load(a.old, a.prefix, 0)
    new, nn = load(a.new, a.prefix, a.max_events)
    res = {"old": a.old, "new": a.new, "files": {"old": no, "new": nn}, "rows": {}}
    for k in sorted(set(old) | set(new), key=lambda x: (x != MASS[a.prefix], x)):
        name = "nominal" if k == MASS[a.prefix] else k.split("_mass_calo_")[1]
        res["rows"][name] = {"old": stats(old[k]) if k in old else None, "new": stats(new[k]) if k in new else None}
    for n, r in res["rows"].items():
        print(f"{n:18s} old {r['old']}  new {r['new']}")
    if a.out:
        open(a.out, "w").write(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
