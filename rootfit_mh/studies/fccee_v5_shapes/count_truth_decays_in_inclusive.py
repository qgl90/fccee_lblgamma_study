#!/usr/bin/env python3
"""Count genuine Lb -> Lambda gamma and Lb -> Lambda eta/pi0 candidates in inclusive Z samples.

Truth is used as an evaluation label only. Categories per Stage 1 candidate:
  direct_gamma   : lb_truth_matched == 1 (p, pi from one Lambda; Lambda and photon
                   from one Lb of the candidate's sign)
  partial_eta / partial_pi0 : fitted Lambda truth-matched, chosen photon's parent is
                   an eta (221) / pi0 (111) whose parent is the Lambda's parent, which
                   is a Lambda_b (|pdg| 5122)
Counts are given for all Stage 1 candidates and for the offline pre-BDT region
used by the fit tables (|m(p pi)-m_Lambda| <= 12.5 MeV, E(Lb) >= 10.5 GeV,
4.7 <= m <= 6.5 GeV). Generated-level counts need the EDM4hep inputs and are
not computed here.
"""
import argparse
import glob
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs"
GLOBS = {s: f"{EOS}/{s}_full_condor/stage1_v5_flavtag_20261006/p8_ee_{s.capitalize()}_ecm91/chunk_*.root"
         for s in ("zbb", "zcc", "zss")}
BR = ["lb_truth_matched", "lb_lambda_slot", "lb_proton_index", "lb_photon_index", "lb_sign",
      "lambda_truth_matched", "reco_mc_parent_index", "reco_mc_parent_pdg",
      "reco_mc_grandparent_index", "reco_mc_grandparent_pdg",
      "lb_mass", "lb_energy", "lb_lambda_mass", "lb_cos_theta_p"]


def one(path):
    with uproot.open(path) as f:
        processed = int(f["eventsProcessed"].member("fVal"))
        a = f["events"].arrays(BR)
    region = ((a.lb_energy >= 10.5) & (abs(a.lb_lambda_mass - 1.115683) <= 0.0125)
              & (a.lb_mass >= 4.7) & (a.lb_mass <= 6.5))
    lam_ok = a.lambda_truth_matched[a.lb_lambda_slot] == 1
    g, p = a.lb_photon_index, a.lb_proton_index
    meson_pdg = abs(a.reco_mc_parent_pdg[g])
    same_parent = (a.reco_mc_grandparent_index[g] >= 0) & (a.reco_mc_grandparent_index[g] == a.reco_mc_grandparent_index[p])
    lb_parent = abs(a.reco_mc_grandparent_pdg[p]) == 5122
    partial = lam_ok & same_parent & lb_parent
    cats = {"direct_gamma": a.lb_truth_matched == 1,
            "partial_eta": partial & (meson_pdg == 221),
            "partial_pi0": partial & (meson_pdg == 111)}
    out = {"processed": processed, "candidates": int(ak.sum(ak.num(a.lb_mass))),
           "candidates_region": int(ak.sum(region))}
    rows = []
    for name, m in cats.items():
        out[name] = int(ak.sum(m))
        out[name + "_region"] = int(ak.sum(m & region))
        out[name + "_events"] = int(ak.sum(ak.any(m, axis=1)))
        sel = m & region
        for mass, cth, sign in zip(ak.to_numpy(ak.flatten(a.lb_mass[sel])), ak.to_numpy(ak.flatten(a.lb_cos_theta_p[sel])),
                                   ak.to_numpy(ak.flatten(a.lb_sign[sel]))):
            rows.append([name, path, float(mass), float(cth), int(sign)])
    return out, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--max-files", type=int, default=0)
    args = ap.parse_args()
    summary, rows = {}, []
    for sample, pattern in GLOBS.items():
        files = sorted(glob.glob(pattern))[: args.max_files or None]
        with ThreadPoolExecutor(args.workers) as ex:
            res = list(ex.map(one, files))
        tot = {k: sum(r[0][k] for r in res) for k in res[0][0]}
        tot["files"] = len(files)
        summary[sample] = tot
        for r in res:
            rows += [[sample] + x for x in r[1]]
        print(sample, json.dumps(tot), flush=True)
    args.output.write_text(json.dumps({"summary": summary, "region_candidates": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
