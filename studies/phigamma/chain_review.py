#!/usr/bin/env python3
"""Bs -> phi gamma Stage 1 review per calorimeter design: signal, wrong combinations, B0 -> K*0 gamma and Z -> bb.

  chain_review.py DIR --out OUT.json        DIR/<design>/{phi_signal,phi_kst,phi_zbb}.root from run_chains.sh

Signal: truth-matched candidates and wrong combinations separately; B mass half width of the central 68%; decay-time
resolution and mean cos(dm_s dt) for the direction-constrained (reference) and vertex-only times, on Stage 1 selected
candidates. K* gamma: true K*0 gamma decays taken as phi gamma, without PID and with the perfect-PID flag, plus the other
candidates of that sample. Z -> bb: all candidates. Peak window: B mass within +-2.5 x the signal half width of the signal
median. Counts are for forced samples or 1,000 events, not physical yields.
"""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

DM_S = 17.765  # ps^-1, as in decay_time_resolution.py
DESIGNS = ("delphes", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best")
COLS = ["bp_mass", "bp_phi_mass", "bp_truth_matched", "bp_pid_ok", "bp_t", "bp_t_err", "bp_t_vertex", "bp_t_valid", "bp_t_true",
        "bp_kplus_index", "bp_kminus_index", "bp_photon_index", "reco_mc_index", "reco_mc_pdg", "reco_mc_parent_index",
        "reco_mc_parent_pdg", "input_entry"]
RNG = np.random.default_rng(20261223)


def half68(x):
    return float(np.subtract(*np.percentile(x, [84, 16])) / 2) if len(x) > 1 else float("nan")


def with_error(f, x):
    return [f(x), float(np.std([f(RNG.choice(x, len(x))) for _ in range(200)]))]


def load(path):
    t = uproot.open(path)["events"]
    if t.num_entries == 0:
        return None
    a = t.arrays(COLS)
    plus, minus, photon = (a[f"bp_{n}_index"] for n in ("kplus", "kminus", "photon"))
    pid = lambda i: abs(a.reco_mc_pdg[i])  # noqa: E731
    # true K*0 -> K pi with the photon from a B0 as well; one forced decay chain, so a shared B0 is implied by the parents
    a["kstg"] = ((pid(plus) + pid(minus) == 321 + 211) & (a.reco_mc_parent_index[plus] == a.reco_mc_parent_index[minus])
                 & (abs(a.reco_mc_parent_pdg[plus]) == 313) & (pid(photon) == 22) & (abs(a.reco_mc_parent_pdg[photon]) == 511))
    key = 10**8 * plus + 10**4 * minus + photon
    assert all(len(set(k)) == len(k) for k in ak.to_list(key)), f"duplicate candidates in {path}"
    return a


def count(mask):
    n = ak.to_numpy(ak.sum(mask, axis=1))
    return {"candidates": int(n.sum()), "events": int((n > 0).sum())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir", type=Path); ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    out = {"input": str(a.dir), "dm_s_per_ps": DM_S, "designs": {}}
    for d in DESIGNS:
        r = out["designs"][d] = {}
        s = load(a.dir / d / "phi_signal.root")
        t = s.bp_truth_matched == 1
        flat = lambda n, m=t: ak.to_numpy(ak.flatten(s[n][m]))  # noqa: E731
        mass = flat("bp_mass"); width = half68(mass); mid = float(np.median(mass))
        peak = lambda x: abs(x.bp_mass - mid) < 2.5 * width  # noqa: E731
        r["signal"] = {"matched": count(t), "matched_in_peak": count(t & peak(s)), "wrong": count(~t), "wrong_in_peak": count(~t & peak(s)),
                       "wrong_true_kk": count(~t & (s.bp_pid_ok == 1)), "mass_median_gev": mid,
                       "mass_half68_mev": [1e3 * v for v in with_error(half68, mass)],
                       "phi_mass_half68_mev": 1e3 * half68(flat("bp_phi_mass")), "fraction_phi_within_10mev":
                       float(np.mean(abs(flat("bp_phi_mass") - 1.019461) < 0.01))}
        ok, true = flat("bp_t_valid") == 1, flat("bp_t_true")
        r["time"] = {"invalid": int((~ok).sum())}
        for label, col in (("direction", "bp_t"), ("vertex", "bp_t_vertex")):
            dt = (flat(col) - true)[ok]
            c = np.cos(DM_S * dt)
            r["time"][label] = {"sigma_fs": [1e3 * v for v in with_error(half68, dt)], "median_shift_fs": 1e3 * float(np.median(dt)),
                                "rms_fs": 1e3 * float(np.std(dt)), "amplitude": [float(c.mean()), float(c.std() / np.sqrt(len(c)))]}
        r["time"]["direction"]["pull"] = half68(((flat("bp_t") - true) / flat("bp_t_err"))[ok])
        for sample in ("phi_kst", "phi_zbb"):
            path = a.dir / d / f"{sample}.root"
            if not path.is_file():
                continue
            b = load(path)
            if b is None:
                r[sample] = {"empty": True}; continue
            narrow = abs(b.bp_phi_mass - 1.019461) < 0.01
            kinds = {"kstgamma": b.kstg, "other": ~b.kstg} if sample == "phi_kst" else {"all": b.bp_mass > 0}
            r[sample] = {k: {"stored": count(m), "stored_perfect_pid": count(m & (b.bp_pid_ok == 1)), "peak": count(m & peak(b)),
                             "peak_narrow_phi": count(m & peak(b) & narrow), "peak_perfect_pid": count(m & peak(b) & (b.bp_pid_ok == 1)),
                             "mass_mean_gev": float(ak.mean(b.bp_mass[m])) if ak.any(m) else None} for k, m in kinds.items()}
        print(f"\n{d}: {json.dumps(r)}")
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
