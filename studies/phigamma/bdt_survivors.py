#!/usr/bin/env python3
"""Truth origin and mass shape of the Z->bb candidates that pass the phi gamma BDTs (scores from train_phigamma_bdt.py).

  myenv/bin/python studies/phigamma/bdt_survivors.py --scores OUT.npz --bdt OUT.json --out SURVIVORS.json [--zbb DIR]
"""
import argparse
import collections
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from train_phigamma_bdt import EOS, M_BS, WINDOW

BR = ["bp_kplus_index", "bp_kminus_index", "bp_photon_index", "reco_mc_pdg", "reco_mc_parent_pdg", "reco_mc_parent_index",
      "reco_mc_index", "bp_mass", "bp_phi_mass"]


def read(p):
    a = uproot.open(p)["events"].arrays(BR + ["input_entry", "input_file_hash"])
    out = []
    for r in ak.to_list(a):
        ev = r["input_file_hash"] * 1_000_000 + r["input_entry"]
        for j, m in enumerate(r["bp_mass"]):
            legs = [r[f"bp_{x}_index"][j] for x in ("kplus", "kminus", "photon")]
            out.append((ev, m, r["bp_phi_mass"][j], [[r["reco_mc_pdg"][i], r["reco_mc_parent_pdg"][i], r["reco_mc_parent_index"][i]] for i in legs]))
    return out


def label(c):
    (k1, m1, i1), (k2, m2, i2), (g, mg, _) = c
    if abs(k1) == 321 and abs(k2) == 321:
        pair = "phi->KK" if i1 == i2 and abs(m1) == 333 else "KK, not from one phi"
    elif {abs(k1), abs(k2)} == {321, 211}:
        pair = "K*0->K pi" if i1 == i2 and abs(m1) == 313 else "K pi"
    else:
        pair = "other pair"
    ph = {111: "photon from pi0", 221: "photon from eta"}.get(abs(mg), "photon from b hadron" if 500 < abs(mg) < 6000 and str(abs(mg))[0] == "5"
                                                              else "photon from other") if g == 22 else "not a photon"
    return pair + " + " + ph


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zbb", default=f"{EOS}/zbb")
    for x in ("scores", "bdt", "out"):
        ap.add_argument(f"--{x}", type=Path, required=True)
    a = ap.parse_args()
    s, res = np.load(a.scores), json.loads(a.bdt.read_text())
    with ProcessPoolExecutor(8) as ex:
        rows = [r for p in ex.map(read, sorted(Path(a.zbb).glob("chunk_*.root"))) for r in p]
    keep = set(s["bkg_event"].tolist())
    rows = [r for r in rows if r[0] in keep]                      # same order as in the training file
    assert len(rows) == len(s["bkg_event"]) and np.allclose([r[1] for r in rows], s["bkg_mass"])
    m, fold = s["bkg_mass"], s["bkg_fold"]
    bins = np.arange(4.5, 6.51, 0.25)
    out = {"mass_bins": bins.tolist(), "before": np.histogram(m, bins)[0].tolist(), "sets": {}}
    for name, rr in res["results"].items():
        for r in rr:
            if r["signal_eff"] not in (.95, .9, .85):
                continue
            p = s[name + "|b"] > np.take(r["cut"], fold)
            pk = p & (np.abs(m - M_BS) < WINDOW)
            c = collections.Counter(label(rows[i][3]) for i in np.flatnonzero(pk))
            out["sets"][f"{name} @ {r['signal_eff']}"] = {"mass_hist": np.histogram(m[p], bins)[0].tolist(), "peak_origin": dict(c.most_common()),
                "peak_within_10MeV_of_phi": int(sum(abs(rows[i][2] - 1.01946) < .010 for i in np.flatnonzero(pk))), "peak_candidates": int(pk.sum())}
            print(name, r["signal_eff"], json.dumps(out["sets"][f"{name} @ {r['signal_eff']}"]))
    ev = s["bkg_event"]
    pk = np.abs(m - M_BS) < WINDOW
    out["paired_peak_events"] = {}                                # same events, so the comparison is not limited by their number
    for e in (.95, .9, .85):
        sel = {}
        for name in ("without + shape", "with"):
            r = next(q for q in res["results"][name] if q["signal_eff"] == e)
            sel[name] = set(ev[(s[name + "|b"] > np.take(r["cut"], fold)) & pk].tolist())
        x, y = sel["without + shape"], sel["with"]
        out["paired_peak_events"][str(e)] = {"both": len(x & y), "only without + shape": len(x - y), "only with": len(y - x)}
    print(out["paired_peak_events"])
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
