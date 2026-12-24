#!/usr/bin/env python3
"""Which variables reject Z->bb under Bs -> phi gamma? Ablation on existing tuples; no new event processing.

The 1k phi gamma pilots are too small to train on. The K*0 gamma chain has the same topology (displaced track pair +
photon in one thrust hemisphere) and the same variables, with a large unfiltered Z->bb slice:
  train  K*0 gamma signal vs Z->bb candidates of the K*0 gamma chain (event split 50/50)
  test   same Z->bb slice (other half), and the 1,000-event phi gamma signal, never used in training.
Limits: the K*0 gamma chain requires flight significance >= 3 and a K pi mass window; it is a proxy for the phi window.

  nice myenv/bin/python studies/phigamma/bdt_group_study.py --files 60 --out OUT.json
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies"
PHI = f"{EOS}/bs2phigamma_v6_chain_20261223/delphes"
GROUPS = {
    "kinematics": ["photon_energy", "mva_b_p", "mva_b_eta", "mva_gamma1_eta"],
    "activity": ["mva_iso_g1_all_e", "mva_iso_g1_all_n", "mva_iso_c_charged_e", "mva_iso_c_charged_n", "mva_n_same_hemi",
                 "mva_n_opp_hemi", "mva_delta_e", "mva_delta_p"],
    "vertex": ["mva_vertex_chi2"],
    "pointing": ["mva_pointing_cos"],
    "displacement": ["mva_flight_xyz", "mva_flight_xyz_sig", "mva_track1_d0sig", "mva_track2_d0sig"],
    "tagging": [f"ft_{q}_{k}" for q in "BCSQG" for k in ("associated", "other")],
}
SETS = {
    "kinematics": ["kinematics"], "activity": ["activity"], "displacement": ["pointing", "displacement"],
    "kinematics+activity": ["kinematics", "activity"],
    "no lifetime": ["kinematics", "activity", "vertex"],
    "no lifetime+pointing": ["kinematics", "activity", "vertex", "pointing"],
    "no tagging": ["kinematics", "activity", "vertex", "pointing", "displacement"],
    "no lifetime+tagging": ["kinematics", "activity", "vertex", "tagging"],
    "all": list(GROUPS),
}
FEATURES = [f for g in GROUPS.values() for f in g]
SEED = 20261224


def read(args):
    path, p, extra = args
    t = uproot.open(path)["events"]
    a = t.arrays([f"{p}_{f}" for f in FEATURES + extra] + [f"{p}_mass", f"{p}_truth_matched", "event_entry"])
    n = ak.to_numpy(ak.num(a[f"{p}_mass"]))
    out = {f: ak.to_numpy(ak.flatten(a[f"{p}_{f}"])).astype(np.float32) for f in FEATURES + extra + ["mass", "truth_matched"]}
    out["entry"] = np.repeat(ak.to_numpy(a.event_entry), n).astype(np.int64)
    return out


def load(paths, p, extra=(), workers=6):
    with ProcessPoolExecutor(workers) as ex:
        parts = list(ex.map(read, [(x, p, list(extra)) for x in paths]))
    for i, q in enumerate(parts):
        q["event"] = q["entry"] + i * 10_000_000
    return {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}


def matrix(d, feats, mask=slice(None)):
    x = np.column_stack([d[f][mask] for f in feats])
    x[~np.isfinite(x)] = -999.
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", type=int, default=60)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    import xgboost as xgb

    bkg = load([f"{EOS}/zbb_v5_mva_kst/stage1/zbb/chunk_{i}.root" for i in range(a.files)], "bk")
    sig = load(sorted(str(x) for x in Path(f"{EOS}/sig_v5_mva_kst/stage1/bs2kstgamma").glob("*.root"))[:40], "bk")
    phi = load([f"{PHI}/phi_signal.root"], "bp", ("t_true", "t"))
    phb = load([f"{PHI}/phi_zbb.root"], "bp")
    bm, sm, pm = bkg["truth_matched"] != 1, sig["truth_matched"] == 1, phi["truth_matched"] == 1
    tr_b, tr_s = bkg["event"] % 2 == 0, sig["event"] % 2 == 0
    n_ev = a.files * 100_000 / 2          # generated Z->bb events in the test half (100,000 per central file)
    res = {"seed": SEED, "zbb_files": a.files, "test_zbb_events": n_ev, "features": GROUPS, "sets": SETS,
           "counts": {"zbb_train": int((bm & tr_b).sum()), "zbb_test": int((bm & ~tr_b).sum()),
                      "zbb_test_events_with_candidate": int(len(np.unique(bkg["event"][bm & ~tr_b]))),
                      "kst_signal_train": int((sm & tr_s).sum()), "phi_signal": int(pm.sum()), "phi_zbb": len(phb["mass"])},
           "results": {}}
    ev = bkg["event"][bm & ~tr_b]
    peak = np.abs(bkg["mass"][bm & ~tr_b] - 5.367) < 0.208
    res["counts"]["zbb_test_events_in_peak"] = int(len(np.unique(ev[peak])))
    tbins = [0, .5, 1, 2, 4, 20]
    curves = {}
    for name, groups in SETS.items():
        feats = [f for g in groups for f in GROUPS[g]]
        x = np.vstack([matrix(sig, feats, sm & tr_s), matrix(bkg, feats, bm & tr_b)])
        y = np.r_[np.ones((sm & tr_s).sum()), np.zeros((bm & tr_b).sum())]
        w = np.where(y == 1, len(y) / (2 * y.sum()), len(y) / (2 * (1 - y).sum()))
        clf = xgb.XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.08, subsample=0.8, colsample_bytree=0.8,
                                tree_method="hist", random_state=SEED, n_jobs=a.jobs)
        clf.fit(x, y, sample_weight=w)
        s = lambda d, m: clf.predict(matrix(d, feats, m), output_margin=True)  # noqa: E731
        sb, sk, sp, sz = s(bkg, bm & ~tr_b), s(sig, sm & ~tr_s), s(phi, pm), s(phb, slice(None))
        order = np.argsort(-sb)
        rows = []
        for eff in (.99, .98, .95, .9, .85, .8, .7):
            cut = np.quantile(sp, 1 - eff)
            npass = len(np.unique(ev[sb > cut]))
            tt = phi["t_true"][pm]
            rows.append({"phi_eff": eff, "cut": float(cut), "kst_eff": float((sk > cut).mean()), "zbb_events_pass": npass,
                         "per_candidate_event": npass / res["counts"]["zbb_test_events_with_candidate"], "per_zbb_event": npass / n_ev,
                         # in the Bs peak of the reference detector, +-2.5 x 83 MeV, by candidate mass
                         "peak_events_pass": len(np.unique(ev[(sb > cut) & peak])),
                         "phi_zbb_candidates_pass": int((sz > cut).sum()),
                         "eff_vs_time": [float((sp[(tt >= lo) & (tt < hi)] > cut).mean()) for lo, hi in zip(tbins, tbins[1:])]})
        res["results"][name] = rows
        gain = clf.get_booster().get_score(importance_type="total_gain")
        tot = sum(gain.values())
        res.setdefault("importance", {})[name] = {feats[int(k[1:])]: v / tot for k, v in sorted(gain.items(), key=lambda z: -z[1])}
        r = rows[2]
        print(f"{name:22s} at 95% phi eff: {r['zbb_events_pass']:6d} events, {r['per_candidate_event']:.1e} of candidate events; "
              f"85%: {rows[4]['per_candidate_event']:.1e}; phi zbb left {r['phi_zbb_candidates_pass']}; eff(t) {[round(v, 2) for v in r['eff_vs_time']]}", flush=True)
    res["time_bins_ps"] = tbins
    # signal and background in the peak at 6e12 Z: B(Z->bb) = 0.1512, 2.4e6 selected phi gamma decays (cp_projection)
    n_sig = json.loads((Path(__file__).resolve().parents[2] / "docs/data/bs2phigamma_cp_projection_20261223.json").read_text())["designs"]["delphes"]["events"]
    n_zbb = 6e12 * 0.1512
    for rows in res["results"].values():
        for q in rows:
            q["expected_signal"], q["expected_background_in_peak"] = n_sig * q["phi_eff"], q["peak_events_pass"] / n_ev * n_zbb
            q["error_factor"] = float(np.sqrt((1 + q["expected_background_in_peak"] / q["expected_signal"]) / q["phi_eff"]))
    # simple cuts, applied to the phi gamma pilot and to the proxy background
    res["simple_cuts"] = {}
    for var, vals in (("mva_b_p", (15, 20, 25, 30)), ("mva_delta_e", (-40, -30, -25, -20)), ("photon_energy", (4, 6, 8))):
        for v in vals:
            res["simple_cuts"][f"{var} > {v}"] = [float((phi[var][pm] > v).mean()), float((bkg[var][bm] > v).mean()), float((phb[var] > v).mean())]
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["counts"]), json.dumps(res["simple_cuts"], indent=0))


if __name__ == "__main__":
    main()
