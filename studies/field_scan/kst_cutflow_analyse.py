"""Cumulative cutflow from the relaxed-cut variants + per-cut N-1 view from the fully relaxed variant (v4)."""
import json, glob
import awkward as ak, numpy as np, uproot
D = "/tmp/rquaglia@cern.ch/fcc_bdt_20261205/kst_cutflow"
S = ["s0_original", "s3_new_idea", "s4_new_alfa"]
V = ["v4_wide_windows", "v3_no_hemi", "v2_no_chi2", "v1_no_flightsig", "v0_nominal"]
LAB = {"v4_wide_windows": "PV + photon + tracks, vertex fit, any K* / B mass", "v3_no_hemi": "+ |m(Kpi)-m(K*)|<100 MeV, 4.5<m(B)<6.5",
       "v2_no_chi2": "+ same hemisphere", "v1_no_flightsig": "+ vertex chi2 <= 25", "v0_nominal": "+ flight significance >= 3 (nominal)"}
res = {}
for s in S:
    r = {}
    for v in V:
        f = f"{D}/out/stage1/{s}__{v}/chunk_0.root"
        t = uproot.open(f)["events"]
        a = t.arrays(["bk_truth_matched"])
        r[v] = int(ak.sum(ak.any(a.bk_truth_matched == 1, axis=1)))
    # N-1 on truth-matched candidates of the relaxed sample
    t = uproot.open(f"{D}/out/stage1/{s}__v4_wide_windows/chunk_0.root")["events"]
    a = t.arrays(["bk_truth_matched", "bk_kst_slot", "bk_kst_mass", "bk_mass", "bk_same_hemisphere",
                  "kst_vertex_chi2", "kst_flight_xyz_sig", "kst_flight_xyz"])
    tm = a.bk_truth_matched == 1
    sl = a.bk_kst_slot[tm]
    chi2 = ak.flatten(a.kst_vertex_chi2[sl]); fs = ak.flatten(a.kst_flight_xyz_sig[sl]); fl = ak.flatten(a.kst_flight_xyz[sl])
    km = ak.flatten(a.bk_kst_mass[tm]); bm = ak.flatten(a.bk_mass[tm]); hem = ak.flatten(a.bk_same_hemisphere[tm])
    n = len(chi2)
    q = lambda x: [round(float(v), 3) for v in np.percentile(ak.to_numpy(x), [16, 50, 84])]
    r["truth_candidates_relaxed"] = n
    r["fail_fraction"] = {"kst_window": float(ak.mean(abs(km - 0.89555) >= 0.1)), "b_window": float(ak.mean((bm < 4.5) | (bm > 6.5))),
                          "hemisphere": float(ak.mean(hem == 0)), "chi2>25": float(ak.mean(chi2 > 25)), "flightsig<3": float(ak.mean(fs < 3))}
    r["quantiles_16_50_84"] = {"chi2": q(chi2), "flight_sig": q(fs), "flight_mm": q(fl), "b_mass": q(bm)}
    # flight resolution proxy: sigma = flight / significance
    sig = ak.to_numpy(fl / fs); sig = sig[np.isfinite(sig) & (sig > 0)]
    r["quantiles_16_50_84"]["flight_sigma_mm"] = [round(float(x), 4) for x in np.percentile(sig, [16, 50, 84])]
    res[s] = r
json.dump(res, open(f"{D}/cutflow.json", "w"), indent=1)
print(f"{'step':52s}" + "".join(f"{s:>14s}" for s in S))
for v in V:
    print(f"{LAB[v]:52s}" + "".join(f"{res[s][v]:14d}" for s in S))
for k in ("fail_fraction", "quantiles_16_50_84"):
    for kk in res[S[0]][k]:
        print(f"{k[:4]} {kk:46s}" + "".join(f"{str(res[s][k][kk]):>28s}" for s in S))
