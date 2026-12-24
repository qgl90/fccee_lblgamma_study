#!/usr/bin/env python3
"""phi gamma background per calorimeter design: frozen BDT on the same 10M Z->bb events in every design.

Mass window per design: +-2.5 half-widths (half of the central 68%), signal of about 1,600 decays (1,000 of the v6 pilot + 1,000 of v7).
  python studies/phigamma/design_background.py --scores DIR(<design>.npz) --signal DIR(<design>/stage1_v5.root) --out OUT.json
"""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from apply_phigamma_bdt import MODELS, SETS, one
from bdt_survivors import label
from train_phigamma_bdt import M_BS, N_Z_BB, PRODUCED

PILOT = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bs2phigamma_v6_chain_20261223"
ORDER = ["cld", "delphes", "idea_delphes", "allegro", "grainita", "idea_crystal", "best"]
KST = "K*0->K pi + photon from b hadron"
BINS = np.arange(4.5, 6.51, 0.1)

ap = argparse.ArgumentParser()
ap.add_argument("--scores", type=Path, required=True)
ap.add_argument("--signal", type=Path, required=True)
ap.add_argument("--full", type=Path, default=Path("docs/data/bs2phigamma_bdt_full_zbb_20261224.json"))
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
cuts = {s: json.loads(Path(MODELS, f, "features_and_cuts.json").read_text())["cuts"] for s, f in SETS.items()}
D, survivors = {}, {}
for d in ORDER:
    z = np.load(a.scores / f"{d}.npz")
    n_ev = int(z["processed"])
    z = {k: z[k][~z["true_event"]] for k in z.files if z[k].ndim}
    x, _, _ = one((str(a.signal / d / "stage1_v5.root"), MODELS, 0))
    x = {k: v[x["truth_matched"] == 1] for k, v in x.items()}
    with uproot.open(f"{PILOT}/{d}/phi_signal.root") as r:
        p = r["events"].arrays(["bp_mass", "bp_truth_matched"])
    m = np.r_[x["mass"], ak.to_numpy(ak.flatten(p["bp_mass"][p["bp_truth_matched"] == 1]))]
    width = float(np.quantile(m, .84) - np.quantile(m, .16)) / 2
    half = 2.5 * width
    f_win = float((np.abs(m - M_BS) < half).mean())
    pk = np.abs(z["mass"] - M_BS) < half
    ev = lambda q: len(np.unique(z["event"][q]))  # noqa: E731
    r = {"processed": n_ev, "width_mev": float(1e3 * width), "half_window_mev": float(1e3 * half), "signal_in_window": f_win, "signal_decays": len(m),
         "preselection": {"events": ev(np.ones(len(pk), bool)), "in_window": ev(pk), "per_100mev": ev(pk) / (20 * half)}}
    for s in ("noDLshape", "DL"):
        for e in ("0.98", "0.95", "0.9"):
            b = z["score_" + s] > np.take(cuts[s][e], z["fold"])
            keep = float((x["score_" + s] > np.take(cuts[s][e], x["fold"])).mean())
            i = np.flatnonzero(b)
            lab = np.array([label([(int(q), int(w), int(k)) for q, w, k in zip(z["leg_pdg"][j], z["leg_parent_pdg"][j], z["leg_parent_index"][j])]) for j in i])
            kst = np.zeros(len(pk), bool)
            kst[i[lab == KST]] = True
            n = ev(b & pk)
            S = PRODUCED * (len(x["mass"]) / 1000) * f_win * keep
            Bk = n / n_ev * N_Z_BB
            S0 = PRODUCED * (len(x["mass"]) / 1000) * f_win
            g = lambda v: float(np.sqrt((1 + v / S) * S0 / S))  # noqa: E731
            r[f"{s} @ {e}"] = {"signal_kept": keep, "events": ev(b), "in_window": n, "kstar_all": ev(kst), "kstar_in_window": ev(kst & pk),
                               "kstar_mass": sorted(round(float(v), 3) for v in z["mass"][kst]), "S": S, "B": Bk, "error_growth": g(Bk),
                               "error_growth_down_up": [g(Bk * max(0, 1 - 1 / max(n, 1) ** .5)), g(Bk * (1 + 1 / max(n, 1) ** .5))],
                               "mass_hist": np.histogram(z["mass"][b], BINS)[0].tolist()}
            survivors[d, s, e] = set(z["event"][b].tolist())
    D[d] = r
for d in ORDER:
    r = D[d]
    print(f"{d:13s} width {r['width_mev']:.0f} window {r['half_window_mev']:.0f} in-window {r['signal_in_window']:.3f} presel {r['preselection']['events']} / in window {r['preselection']['in_window']} ({r['preselection']['per_100mev']:.0f}/100MeV)")
    for s in ("noDLshape", "DL"):
        for e in ("0.98", "0.95", "0.9"):
            q, k, ref = r[f"{s} @ {e}"], survivors[d, s, e], survivors["delphes", s, e]
            q["events_shared_with_reference"] = len(k & ref)
            print(f"    {s:9s} {e}: sig {q['signal_kept']:.3f} all {q['events']} (shared {len(k & ref)}) window {q['in_window']} K*g {q['kstar_in_window']}/{q['kstar_all']} growth {q['error_growth']:.2f} [{q['error_growth_down_up'][0]:.2f},{q['error_growth_down_up'][1]:.2f}]")
    print("    K*g masses at 90%", r["noDLshape @ 0.9"]["kstar_mass"])
# Estimate with small statistical error: full-sample counts of the reference, smooth part scaled with the window width and with the
# BDT rejection of the design (events left at the 98% cut, K*gamma excluded); K*gamma part scaled with its events in the window (90% cut).
full = json.loads(a.full.read_text())
fr, n_full = full["results"]["without + shape @ 0.9"], full["zbb_processed"]
q0 = D["delphes"]["noDLshape @ 0.98"]
for d in ORDER:
    r, q = D[d], D[d]["noDLshape @ 0.98"]
    rej = (q["events"] - q["kstar_all"]) / (q0["events"] - q0["kstar_all"])
    kf = min(1., r["noDLshape @ 0.9"]["kstar_in_window"] / D["delphes"]["noDLshape @ 0.9"]["kstar_in_window"])
    r["estimate"] = {"bdt_rejection_ratio": rej, "kstar_factor": kf}
    for t, c in fr.items():
        k = c["kstar_gamma_in_peak"] * kf
        n = (c["zbb_events_in_peak"] - c["kstar_gamma_in_peak"]) * r["half_window_mev"] / 208. * rej + k
        S0 = PRODUCED * .8125 * r["signal_in_window"]
        kept = c["signal_kept"]
        r["estimate"][t] = {"events_full_sample": n, "kstar": k, "error_growth": float(np.sqrt((1 + n / n_full * N_Z_BB / (S0 * kept)) / kept))}
    print(d, "rejection", round(rej, 2), {t: (round(v["events_full_sample"]), round(v["error_growth"], 2)) for t, v in r["estimate"].items() if isinstance(v, dict)})
a.out.write_text(json.dumps({"bins": BINS.round(2).tolist(), "models": MODELS, "designs": D}, indent=1) + "\n")
