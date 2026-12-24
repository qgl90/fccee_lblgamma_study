#!/usr/bin/env python3
"""Train and test the Bs -> phi gamma BDT against Z->bb, with and without decay-length variables.

Input: study bs2phigamma_v7_100k_20261224 (100k signal decays; 10M central Z->bb events; selection v7, reference detector).
Two folds by (input_file_hash, input_entry): each event is scored by the model that did not see it, so the whole sample
is a test sample. The cut at a given signal efficiency is set separately in each fold.
Signal: truth-matched candidates. Background: Z->bb events without a true phi gamma candidate.
Not used in the training: candidate and phi masses, decay times, and (only listed) the opening angle.

  nice myenv/bin/python studies/phigamma/train_phigamma_bdt.py --out OUT.json --scores OUT.npz [--signal DIR --zbb DIR]
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bs2phigamma_v7_100k_20261224/stage1"
GEN_SIGNAL, GEN_ZBB, PRODUCED, N_Z_BB = 100_000, 10_000_000, 2_992_680., 6e12 * 0.1512
M_BS, WINDOW, SEED = 5.36693, 0.208, 20261224
EFFS = (.99, .98, .95, .9, .85, .8, .7)
TBINS = [0, .5, 1, 2, 4, 20]
GROUPS = {
    "momenta": ["photon_energy", "mva_b_p", "mva_b_eta", "mva_gamma1_eta"],
    "activity": ["mva_iso_g1_all_e", "mva_iso_g1_all_n", "mva_iso_c_charged_e", "mva_iso_c_charged_n", "mva_n_same_hemi",
                 "mva_n_opp_hemi", "mva_delta_e", "mva_delta_p"],
    "vertex": ["mva_vertex_chi2"],
    "decay length": ["mva_pointing_cos", "mva_flight_xyz", "mva_flight_xyz_sig", "mva_track1_d0sig", "mva_track2_d0sig"],
    "event shape": ["top_cos_thrust_b", "top_cos_thrust_hh", "top_cos_thrust_gamma", "top_e_same_rest", "top_e_same_rest_charged",
                    "top_e_opp", "top_e_opp_charged", "top_b_energy_fraction", "top_e_cone03", "top_e_cone05", "top_e_cone10",
                    "top_n_cone03", "top_n_cone05", "top_n_cone10"],
    "other displaced tracks": ["top_n_displaced_same", "top_n_displaced_opp"],
    "helicity": ["top_cos_helicity"],
    "jet flavour": [f"ft_{q}_{k}" for q in "BCSQG" for k in ("associated", "other")],
}
BASE = ["momenta", "activity", "vertex"]
SETS = {
    "without": BASE,                                                          # "no lifetime" of 2026-12-23
    "without + shape": BASE + ["event shape", "other displaced tracks", "helicity"],
    "with": BASE + ["decay length"],                                          # "no tagging" of 2026-12-23
    "with + shape": BASE + ["decay length", "event shape", "other displaced tracks", "helicity"],
    "with + jet flavour": BASE + ["decay length", "jet flavour"],             # "all" of 2026-12-23
}
FEATURES = [f for g in GROUPS.values() for f in g]


def read(path):
    t = uproot.open(path)["events"]
    keep = FEATURES + ["mass", "truth_matched", "t_true"]
    a = t.arrays([f"bp_{f}" for f in keep] + ["input_entry", "input_file_hash"])
    n = ak.to_numpy(ak.num(a["bp_mass"]))
    out = {f: ak.to_numpy(ak.flatten(a[f"bp_{f}"])).astype(np.float32) for f in keep}
    for k in ("input_entry", "input_file_hash"):
        out[k] = np.repeat(ak.to_numpy(a[k]).astype(np.int64), n)
    return out, len(n)


def load(folder, rows, cands):
    paths = sorted(Path(folder).glob("chunk_*.root"))
    with ProcessPoolExecutor(6) as ex:
        parts = list(ex.map(read, paths))
    d = {k: np.concatenate([p[0][k] for p in parts]) for k in parts[0][0]}
    got = (len(paths), sum(p[1] for p in parts), len(d["mass"]))
    assert got == (100, rows, cands), f"{folder}: files, events, candidates {got}"
    d["event"] = d["input_file_hash"] * 1_000_000 + d["input_entry"]
    assert len(np.unique(d["event"])) == rows, "event identity is not unique"
    d["fold"] = d["input_entry"] % 2
    return d


def matrix(d, feats):
    x = np.column_stack([d[f] for f in feats])
    x[~np.isfinite(x)] = -999.
    return x


def auc(s, b):
    r = np.argsort(np.argsort(np.r_[s, b], kind="stable"), kind="stable") + 1.
    return float((r[:len(s)].sum() - len(s) * (len(s) + 1) / 2) / (len(s) * len(b)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--signal", default=f"{EOS}/bs2phigamma")
    ap.add_argument("--zbb", default=f"{EOS}/zbb")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--models", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--scores", type=Path)
    a = ap.parse_args()
    import xgboost as xgb

    sig, raw = load(a.signal, 82652, 102307), load(a.zbb, 66508, 107083)
    true_ev = np.unique(raw["event"][raw["truth_matched"] == 1])
    central = {k: v[raw["truth_matched"] == 1] for k, v in raw.items()}      # genuine phi gamma in the central sample
    bm = ~np.isin(raw["event"], true_ev)
    bkg = {k: v[bm] for k, v in raw.items()}
    sm = sig["truth_matched"] == 1
    sig = {k: v[sm] for k, v in sig.items()}
    n_sig = len(np.unique(sig["event"]))
    assert n_sig == len(sig["event"]) == 81252 and len(true_ev) == 41, (n_sig, len(sig["event"]), len(true_ev))
    in_peak = lambda d: np.abs(d["mass"] - M_BS) < WINDOW  # noqa: E731
    sp, bp = in_peak(sig), in_peak(bkg)
    res = {"seed": SEED, "input": EOS, "features": GROUPS, "sets": SETS, "time_bins_ps": TBINS, "peak_half_window_gev": WINDOW,
           "counts": {"signal_generated": GEN_SIGNAL, "signal": n_sig, "signal_in_peak": int(sp.sum()), "zbb_processed": GEN_ZBB,
                      "zbb_events": int(len(np.unique(bkg["event"]))), "zbb_candidates": len(bkg["mass"]),
                      "zbb_events_in_peak": int(len(np.unique(bkg["event"][bp]))), "central_true_events_removed": len(true_ev)},
           "results": {}, "importance": {}, "auc": {}}
    store = {}
    par = dict(n_estimators=300, max_depth=4, learning_rate=0.08, subsample=0.8, colsample_bytree=0.8, tree_method="hist",
               random_state=SEED, n_jobs=a.jobs)                              # as on 2026-12-23, not tuned
    for name, groups in SETS.items():
        feats = [f for g in groups for f in GROUPS[g]]
        xs, xb, xc = (matrix(d, feats) for d in (sig, bkg, central))
        ss, sb, sc = np.zeros(len(xs)), np.zeros(len(xb)), np.zeros(len(xc))
        train_auc, gain = [], {}
        for k in (0, 1):
            ts, tb = sig["fold"] != k, bkg["fold"] != k                        # train on the other fold
            x, y = np.vstack([xs[ts], xb[tb]]), np.r_[np.ones(ts.sum()), np.zeros(tb.sum())]
            w = np.where(y == 1, len(y) / (2 * y.sum()), len(y) / (2 * (1 - y).sum()))
            clf = xgb.XGBClassifier(**par).fit(x, y, sample_weight=w)
            f = lambda z: clf.predict(z, output_margin=True)  # noqa: E731
            ss[~ts], sb[~tb], sc[central["fold"] == k] = f(xs[~ts]), f(xb[~tb]), f(xc[central["fold"] == k])
            train_auc.append(auc(f(xs[ts]), f(xb[tb])))
            for i, v in clf.get_booster().get_score(importance_type="total_gain").items():
                gain[feats[int(i[1:])]] = gain.get(feats[int(i[1:])], 0) + v
            if a.models:
                a.models.mkdir(parents=True, exist_ok=True)
                clf.save_model(a.models / f"{name.replace(' ', '_').replace('+', 'plus')}_fold{k}.json")
        res["auc"][name] = {"train": train_auc, "test": auc(ss, sb)}
        res["importance"][name] = {k: v / sum(gain.values()) for k, v in sorted(gain.items(), key=lambda z: -z[1])}
        store[name + "|s"], store[name + "|b"] = ss.astype(np.float32), sb.astype(np.float32)
        rows = []
        for eff in EFFS:
            cut = [np.quantile(ss[sig["fold"] == k], 1 - eff) for k in (0, 1)]
            ps, pb, pc = (s > np.take(cut, d["fold"]) for s, d in ((ss, sig), (sb, bkg), (sc, central)))
            ev = lambda m: int(len(np.unique(bkg["event"][m])))  # noqa: E731
            n, n_pk = ev(pb), ev(pb & bp)
            tb = [(sig["t_true"] >= lo) & (sig["t_true"] < hi) for lo, hi in zip(TBINS, TBINS[1:])]
            e_t = [float(ps[m].mean()) for m in tb]
            s_exp, b_exp = PRODUCED * (ps & sp).sum() / GEN_SIGNAL, n_pk / GEN_ZBB * N_Z_BB
            s0 = PRODUCED * sp.sum() / GEN_SIGNAL
            rows.append({"signal_eff": eff, "signal_eff_of_generated": float(ps.sum() / GEN_SIGNAL), "cut": [float(c) for c in cut],
                         "zbb_events": n, "per_zbb_event": n / GEN_ZBB, "zbb_events_in_peak": n_pk,
                         "zbb_candidates": int(pb.sum()), "zbb_candidates_in_peak": int((pb & bp).sum()),
                         "central_true_kept": int(pc.sum()), "central_true": len(sc),
                         "eff_vs_time": e_t, "eff_vs_time_error": [float(np.sqrt(e * (1 - e) / m.sum())) for e, m in zip(e_t, tb)],
                         "expected_signal_in_peak": float(s_exp), "expected_background_in_peak": float(b_exp),
                         "error_growth": float(np.sqrt((1 + b_exp / s_exp) * s0 / s_exp))})
        res["results"][name] = rows
        print(name, "AUC train", np.round(train_auc, 5), "test", round(res["auc"][name]["test"], 5))
        for r in (rows[2], rows[4]):
            print(f"   {r['signal_eff']:.2f}: {r['zbb_events']} events {r['per_zbb_event']:.1e}, in peak {r['zbb_events_in_peak']}, "
                  f"growth {r['error_growth']:.2f}, central true {r['central_true_kept']}/{r['central_true']}, eff(t) {np.round(r['eff_vs_time'], 3)}", flush=True)
        print("   ", {k: round(v, 3) for k, v in list(res["importance"][name].items())[:6]})
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    if a.scores:
        np.savez_compressed(a.scores, sig_mass=sig["mass"], sig_t=sig["t_true"], sig_fold=sig["fold"], bkg_mass=bkg["mass"],
                            bkg_fold=bkg["fold"], bkg_event=bkg["event"], **store)


if __name__ == "__main__":
    main()
