#!/usr/bin/env python3
"""Histograms for the review page of the site, from existing tuples (no event processing).

  nice myenv/bin/python studies/phigamma/review_plot_data.py --out docs/data/review_plot_data_20261223.json
mass, time: truth-matched Bs -> phi gamma, 1,000 generated decays per design (bs2phigamma_v6_chain_20261223).
variables:  the same signal against Z->bb candidates of the K*0 gamma chain (stand-in, 10 files = 1e6 events).
"""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies"
CHAIN = f"{EOS}/bs2phigamma_v6_chain_20261223"
VARS = {"mva_b_p": (0, 50, 25), "mva_delta_e": (-70, 10, 20), "mva_n_same_hemi": (0, 50, 25), "mva_pointing_cos": (-1, 1, 20)}


def hist(x, lo, hi, n):
    h, e = np.histogram(np.clip(x, lo, np.nextafter(hi, lo)), n, (lo, hi))
    return {"lo": lo, "hi": hi, "fraction": (h / h.sum()).round(6).tolist(), "entries": int(h.sum())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    out = {"mass": {}, "time": {}, "variables": {}}
    flat = lambda t, c, m: ak.to_numpy(ak.flatten(t[c][m])).astype(float)  # noqa: E731
    for d in ("cld", "delphes", "idea_crystal"):
        t = uproot.open(f"{CHAIN}/{d}/phi_signal.root")["events"].arrays(
            ["bp_mass", "bp_truth_matched", "bp_t", "bp_t_vertex", "bp_t_true"] + ([f"bp_{v}" for v in VARS] if d == "delphes" else []))
        m = t.bp_truth_matched == 1
        out["mass"][d] = hist(flat(t, "bp_mass", m), 4.95, 5.75, 32)
        if d == "delphes":
            true = flat(t, "bp_t_true", m)
            for k, c in (("direction", "bp_t"), ("vertex", "bp_t_vertex")):
                out["time"][k] = hist(1e3 * (flat(t, c, m) - true), -300, 300, 40)
            sig = {v: flat(t, f"bp_{v}", m) for v in VARS}
    bkg = {v: [] for v in VARS}
    for i in range(10):
        t = uproot.open(f"{EOS}/zbb_v5_mva_kst/stage1/zbb/chunk_{i}.root")["events"].arrays([f"bk_{v}" for v in VARS] + ["bk_truth_matched"])
        for v in VARS:
            bkg[v].append(flat(t, f"bk_{v}", t.bk_truth_matched != 1))
    for v, r in VARS.items():
        out["variables"][v] = {"signal": hist(sig[v], *r), "background": hist(np.concatenate(bkg[v]), *r)}
    a.out.write_text(json.dumps(out) + "\n")
    print({k: list(v) for k, v in out.items()}, {v: out["variables"][v]["background"]["entries"] for v in VARS})


if __name__ == "__main__":
    main()
