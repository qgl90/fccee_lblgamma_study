#!/usr/bin/env python3
"""phi gamma background from Z->cc, Z->ss and Z->uu/dd after the frozen BDT, with and without the b tag of the other jet.

Inputs from apply_phigamma_bdt.py, signal with --keep 0; every file must hold ft_B_other (written since 2026-12-25).
  python studies/phigamma/light_flavour_background.py --signal SIG.npz --zcc ZCC.npz --zss ZSS.npz --zud ZUD.npz --out OUT.json

One surviving event of 10M stands for about 7e4 (cc), 9e4 (ss) or 16e4 (uu/dd) candidates, so the tag cannot be counted
directly at the working point. Its efficiency is measured on the candidates above the loose 98% cut and multiplied in, which
assumes that tag and BDT are independent there. With no event left, the 68% upper limit (1.14 events) is given.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from train_phigamma_bdt import M_BS, N_Z_BB, PRODUCED, WINDOW

M_PHI, N_Z = 1.019461, 6e12
# config/radiative_bf_reference.json for cc and ss; uu/dd = 0.116 + 0.156 (config/gg_b0_bs_theory_20261211.json)
BF = {"zcc": 0.1203, "zss": 0.156, "zud": 0.272}
GENERATED_SIGNAL = 1e5
SCORE, SET = "score_noDLshape", "without + shape"
FULL_ZBB = Path("docs/data/bs2phigamma_bdt_full_zbb_20261224.json")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("signal", *BF, "out"):
        ap.add_argument(f"--{x}", type=Path, required=True)
    ap.add_argument("--tag", type=float, default=0.9, help="cut on ft_B_other")
    ap.add_argument("--bdt", type=Path, default=Path("docs/data/bs2phigamma_bdt_20261224.json"))
    a = ap.parse_args()
    cuts = {r["signal_eff"]: r["cut"] for r in json.loads(a.bdt.read_text())["results"][SET]}
    zbb = json.loads(FULL_ZBB.read_text())
    s = np.load(a.signal)
    s = {k: s[k][s["truth_matched"] == 1] for k in s.files if s[k].ndim}
    above = lambda d, e: d[SCORE] > np.take(cuts[e], d["fold"])                       # noqa: E731
    peak = lambda d: np.abs(d["mass"] - M_BS) < WINDOW                                # noqa: E731
    tagged = lambda d: d["ft_B_other"] > a.tag                                        # noqa: E731
    events = lambda d, m: int(len(np.unique(d["event"][m])))                          # noqa: E731
    steps = {"BDT only": lambda d: np.ones(len(d["mass"]), bool), "phi +-10 MeV": lambda d: np.abs(d["phi_mass"] - M_PHI) < .010}

    ref = above(s, .9) & peak(s)
    out = {"tag_cut": a.tag, "signal_tag_efficiency": float(tagged(s)[ref].mean()), "samples": {}, "results": {}}
    data = {}
    for name in BF:
        f = np.load(getattr(a, name))
        d = data[name] = {k: f[k] for k in f.files if f[k].ndim}
        loose = above(d, .98)
        n, k = events(d, loose), events(d, loose & tagged(d))
        out["samples"][name] = {"processed": int(f["processed"]), "events_per_simulated_event": N_Z * BF[name] / int(f["processed"]),
                                "events_98": n, "tagged_98": k, "tag_efficiency": max(k, 1) / max(n, 1), "tag_efficiency_is_limit": k == 0}
    for step, sel in steps.items():
        sig = PRODUCED * int((ref & sel(s)).sum()) / GENERATED_SIGNAL
        r = {"signal": sig, "samples": {}}
        for name, d in data.items():
            q = out["samples"][name]
            m = above(d, .9) & peak(d) & sel(d)
            n = events(d, m)
            b = (n if n else 1.14) * q["events_per_simulated_event"]
            r["samples"][name] = {"events_in_peak": n, "tagged_in_peak": events(d, m & tagged(d)), "is_limit": n == 0, "B": b,
                                  "B_over_S": b / sig, "B_over_S_error": b / sig / max(n, 1) ** .5,
                                  "B_over_S_tagged": b * q["tag_efficiency"] / (sig * out["signal_tag_efficiency"])}
        r["B_over_S"] = sum(x["B_over_S"] for x in r["samples"].values())
        r["B_over_S_tagged"] = sum(x["B_over_S_tagged"] for x in r["samples"].values())
        z = zbb["results"][f"{SET} @ 0.9"][step]
        r["zbb_B_over_S"] = z["zbb_events_in_peak"] / zbb["zbb_processed"] * N_Z_BB / sig
        out["results"][step] = r
        print(f"{step}: S {sig / 1e6:.2f}M, bb B/S {r['zbb_B_over_S']:.2f}, light flavours B/S {r['B_over_S']:.3f}, after the tag {r['B_over_S_tagged']:.4f}")
        for name, x in r["samples"].items():
            print(f"   {name}: {'<' if x['is_limit'] else ''}{x['events_in_peak'] or 1.14} events in the peak, B/S {x['B_over_S']:.3f} +- {x['B_over_S_error']:.3f},"
                  f" tag keeps {out['samples'][name]['tag_efficiency']:.4f} ({out['samples'][name]['tagged_98']}/{out['samples'][name]['events_98']})")
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
