#!/usr/bin/env python3
"""phi gamma background after the BDT on the full Z->bb sample: phi mass window, perfect kaon identification, origin.

  python studies/phigamma/full_zbb_background.py --zbb PART.npz [PART.npz ...] --signal SIG.npz --out OUT.json
Inputs from apply_phigamma_bdt.py (signal with --keep 0).
"""
import argparse
import collections
import json
from pathlib import Path

import numpy as np

from bdt_survivors import label
from train_phigamma_bdt import M_BS, N_Z_BB, PRODUCED, WINDOW

M_PHI = 1.019461
SETS = {"noDL": "without", "noDLshape": "without + shape", "DL": "with"}
KST_EXCESS = 2.4       # measured K*0 gamma excess of the central sample over the expectation (open question)
BINS = np.arange(4.5, 6.51, 0.1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zbb", nargs="+", required=True)
    ap.add_argument("--signal", required=True)
    ap.add_argument("--bdt", type=Path, default=Path("docs/data/bs2phigamma_bdt_20261224.json"))
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    parts = [np.load(p) for p in a.zbb]
    n_zbb = sum(int(p["processed"]) for p in parts)
    z = {k: np.concatenate([p[k] for p in parts]) for k in parts[0].files if parts[0][k].ndim}
    z = {k: v[~z["true_event"]] for k, v in z.items()}
    s = np.load(a.signal)
    s = {k: s[k][s["truth_matched"] == 1] for k in s.files if s[k].ndim}
    cuts = json.loads(a.bdt.read_text())["results"]
    lab = np.array([label([(int(p), int(m), int(i)) for p, m, i in zip(*t)]) for t in zip(z["leg_pdg"], z["leg_parent_pdg"], z["leg_parent_index"])])
    sp, zp = (np.abs(d["mass"] - M_BS) < WINDOW for d in (s, z))
    s0 = sp.sum()
    win = lambda d, w: np.abs(d["phi_mass"] - M_PHI) < w  # noqa: E731
    steps = {"BDT only": lambda d: np.ones(len(d["mass"]), bool), "phi +-10 MeV": lambda d: win(d, .010),
             "kaon ID": lambda d: d["pid_ok"] == 1, "phi +-10 MeV and kaon ID": lambda d: win(d, .010) & (d["pid_ok"] == 1)}
    ev = lambda m: int(len(np.unique(z["event"][m])))  # noqa: E731
    out = {"zbb_processed": n_zbb, "signal_in_peak_before_bdt": int(s0), "mass_bins": BINS.round(2).tolist(), "results": {}, "window_scan": {}}

    def row(ps, pz):
        n, n_kst = ev(pz & zp), ev(pz & zp & (lab == "K*0->K pi + photon from b hadron"))
        f = (ps & sp).sum() / s0
        sig, b = PRODUCED * (ps & sp).sum() / 1e5, n / n_zbb * N_Z_BB
        g = lambda bb: float(np.sqrt((1 + bb / sig) / f))  # noqa: E731
        return {"signal_kept": float(f), "zbb_events": ev(pz), "zbb_events_in_peak": n, "kstar_gamma_in_peak": n_kst,
                "S": float(sig), "B": float(b), "B_error": float(b / max(n, 1) ** .5), "error_growth": g(b),
                "error_growth_stat": float(g(b + b / max(n, 1) ** .5) - g(b)),
                "error_growth_kstar_corrected": g((n - n_kst * (1 - 1 / KST_EXCESS)) / n_zbb * N_Z_BB)}

    for key, name in SETS.items():
        for r in cuts[name]:
            if r["signal_eff"] == .99:
                continue
            bs, bz = (d["score_" + key] > np.take(r["cut"], d["fold"]) for d in (s, z))
            k = f"{name} @ {r['signal_eff']}"
            out["results"][k] = {t: row(bs & f(s), bz & f(z)) for t, f in steps.items()}
            if r["signal_eff"] == .9:
                for t, f in steps.items():
                    m = bz & f(z)
                    out["results"][k][t]["origin_in_peak"] = dict(collections.Counter(lab[m & zp]).most_common())
                    out["results"][k][t]["mass_hist"] = np.histogram(z["mass"][m], BINS)[0].tolist()
                if name == "without + shape":
                    out["window_scan"] = {w: row(bs & win(s, w / 1e3), bz & win(z, w / 1e3)) for w in (5, 7, 10, 15, 20, 30)}
            if r["signal_eff"] in (.95, .9, .85):
                print(k)
                for t, q in out["results"][k].items():
                    print(f"   {t:26s} signal {q['signal_kept']:.3f} peak {q['zbb_events_in_peak']:5d} (K*g {q['kstar_gamma_in_peak']}) S {q['S']/1e6:.2f}M B {q['B']/1e6:.2f}M "
                          f"growth {q['error_growth']:.3f}+-{q['error_growth_stat']:.3f} K*g-corrected {q['error_growth_kstar_corrected']:.3f}")
    for w, q in out["window_scan"].items():
        print("window", w, round(q["signal_kept"], 3), q["zbb_events_in_peak"], round(q["error_growth"], 3))
    for t in steps:
        print(t, out["results"]["without + shape @ 0.9"][t]["origin_in_peak"])
        print("   ", out["results"]["without + shape @ 0.9"][t]["mass_hist"])
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
