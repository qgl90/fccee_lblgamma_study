#!/usr/bin/env python3
"""Truth breakdown of the residual background after the baseline selection (evaluation labels only).

Baseline: BDT score > 0.99684, fitted |m(p pi) - m_L| <= 3 MeV, narrow Armenteros veto
(+ optional photon-pair vetoes). Non-matched Zbb/Zcc/Zss candidates of the validation +
test partitions, scaled to N_Z by their event fraction; full fit range 4.7-6.5 GeV and the
5.4-5.9 GeV window. Categories, in order of precedence:
  Lb -> Sigma0(*) gamma : photon from a Lambda_b, Lambda from a Sigma0 / Sigma*0
  other Lb partial      : photon from a Lambda_b, Lambda from something else
  photon from pi0 / eta : chosen photon's parent is a pi0 / eta
  K0S pair              : p and pi share a K0S parent
  Lambda + other photon : genuine Lambda pair, photon from anything else
  other                 : no common p-pi parent or unmatched
"""
import argparse, json
from pathlib import Path
import numpy as np
import scan_v5_stage2_fom as scan
import v5_stage2_tables as tables

CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables")
CATS = ["Lb -> Sigma0(*) gamma", "other Lb partial", "photon from pi0", "photon from eta", "K0S pair",
        "Lambda + other photon", "other"]


def category(f):
    ph, pr, lp = f.photon_parent_pdg.to_numpy(), f.pair_parent_pdg.to_numpy(), f.lambda_parent_pdg.to_numpy()
    out = np.full(len(f), "other", dtype=object)
    order = [("Lambda + other photon", pr == 3122), ("K0S pair", pr == 310), ("photon from eta", ph == 221),
             ("photon from pi0", ph == 111), ("other Lb partial", ph == 5122),
             ("Lb -> Sigma0(*) gamma", (ph == 5122) & np.isin(lp, [3212, 3214]))]
    for name, m in order:      # later entries take precedence
        out[m] = name
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--scenario", default="lambda3_arm_narrow")
    ap.add_argument("--score-cut", type=float, default=0.99684)
    args = ap.parse_args()
    res = {"scenario": args.scenario, "score_cut": args.score_cut, "categories": CATS, "samples": {}}
    for s in ("zbb", "zcc", "zss"):
        f, info = tables.load_sample(s, workers=32, cache_dir=CACHE)
        frac = info["split_fraction"]["1"] + info["split_fraction"]["2"]
        m = (scan.selected(f, args.scenario) & (f.v5_bdt_score > args.score_cut).to_numpy()
             & (f.lb_truth_matched != 1).to_numpy() & f.v5_bdt_split.isin([1, 2]).to_numpy())
        sub = f[m]; cat = category(sub); w = sub.weight.to_numpy() / frac
        win = sub.lb_mass.between(5.4, 5.9).to_numpy()
        res["samples"][s] = {c: {"raw_fit_range": int((cat == c).sum()), "expected_fit_range": float(w[cat == c].sum()),
                                 "raw_window": int(((cat == c) & win).sum()), "expected_window": float(w[(cat == c) & win].sum())}
                             for c in CATS}
    args.output.write_text(json.dumps(res, indent=1) + "\n")
    print(f"{'category':24s}" + "".join(f"{s:>22s}" for s in res["samples"]) + "   (raw fit range / raw window)")
    for c in CATS:
        print(f"{c:24s}" + "".join(f"{v[c]['raw_fit_range']:>14d} / {v[c]['raw_window']:<5d}" for v in res["samples"].values()))


if __name__ == "__main__":
    main()
