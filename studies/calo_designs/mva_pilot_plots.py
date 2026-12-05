#!/usr/bin/env python3
"""Signal vs Zbb comparison of the MVA features on the 1k pilots (config/studies/mva_pilot_*.yaml).

Writes presentations/calo_designs_20261205/figures/mva_features_<mode>.png (unit-normalised, truth-matched
signal vs all Zbb candidates) and mva_pilot_summary.json (events, candidates, per-feature non-finite and
missing fractions and medians).
"""
import glob
import json
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "presentations/v5_sensitivity_talk_20261007/plots"))
import talk_style as ts  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

MODES = {"mumu": ("mva_pilot_mumu", "bs2mumugamma", "bs", r"$B_s\to\mu\mu\gamma$"),
         "kst": ("mva_pilot_kst", "bd2kstgamma", "bk", r"$B^0\to K^{*0}\gamma$"),
         "gg": ("mva_pilot_gg", "bs2gammagamma", "gg", r"$B_s\to\gamma\gamma$")}
SHOW = {"bs": ["mva_flight_xyz_sig", "mva_pointing_cos", "mva_iso_g1_all_e", "mva_iso_c_charged_e", "mva_delta_e", "ft_B_other"],
        "bk": ["mva_flight_xyz_sig", "mva_pointing_cos", "mva_iso_g1_all_e", "mva_iso_c_charged_e", "mva_delta_e", "ft_B_other"],
        "gg": ["mva_iso_g1_all_e", "mva_iso_g2_all_e", "mva_delta_e", "mva_delta_p", "mva_n_same_hemi", "ft_B_other"]}


def load(study, sample, prefix):
    files = glob.glob(str(REPO / f"outputs/studies/{study}/stage1/{sample}/*.root"))
    if not files:
        return None, 0
    t = uproot.open(files[0])["events"]
    if t.num_entries == 0:
        return None, 0
    keys = [k for k in t.keys() if k.startswith(f"{prefix}_mva_") or k.startswith(f"{prefix}_ft_")]
    keys += [k for k in (f"{prefix}_truth_matched",) if k in t.keys()]
    return t.arrays(keys), t.num_entries


def main():
    out = {}
    for mode, (study, sig, pre, lab) in MODES.items():
        s, ns = load(study, sig, pre)
        b, nb = load(study, "zbb", pre)
        summ = {"signal_events": ns, "zbb_events_with_candidate": nb, "features": {}}
        if s is None:
            out[mode] = summ; continue
        tm = s[f"{pre}_truth_matched"] == 1
        for k in [f for f in s.fields if f != f"{pre}_truth_matched"]:
            v = ak.to_numpy(ak.flatten(s[k][tm])).astype(float)
            ok = np.isfinite(v) & (v != -999)
            entry = {"signal_nonfinite": float(np.mean(~np.isfinite(v))), "signal_missing": float(np.mean(v == -999)),
                     "signal_median": float(np.median(v[ok])) if ok.any() else None}
            if b is not None:
                w = ak.to_numpy(ak.flatten(b[k])).astype(float); okb = np.isfinite(w) & (w != -999)
                entry.update({"zbb_nonfinite": float(np.mean(~np.isfinite(w))), "zbb_missing": float(np.mean(w == -999)),
                              "zbb_median": float(np.median(w[okb])) if okb.any() else None})
            summ["features"][k] = entry
        summ["signal_truth_matched_candidates"] = int(ak.sum(tm))
        summ["zbb_candidates"] = int(ak.sum(ak.num(b[next(iter(b.fields))]))) if b is not None else 0
        out[mode] = summ
        fig, axs = plt.subplots(2, 3, figsize=(13.5, 7.2))
        for ax, feat in zip(axs.flat, SHOW[pre]):
            k = f"{pre}_{feat}"
            v = ak.to_numpy(ak.flatten(s[k][tm])).astype(float); v = v[np.isfinite(v) & (v != -999)]
            w = ak.to_numpy(ak.flatten(b[k])).astype(float) if b is not None else np.array([])
            w = w[np.isfinite(w) & (w != -999)]
            both = np.concatenate([v, w]) if len(w) else v
            lo, hi = np.percentile(both, [0.5, 99.5]) if len(both) else (0, 1)
            if lo == hi:
                hi = lo + 1
            e = np.linspace(lo, hi, 31)
            ax.hist(np.clip(v, lo, hi), e, density=True, histtype="step", lw=2, color=ts.COLORS["signal"], label=f"{lab} (truth-matched)")
            if len(w):
                ax.hist(np.clip(w, lo, hi), e, density=True, histtype="stepfilled", alpha=0.45, color=ts.COLORS["zbb"], label=r"$Z\to b\bar b$ candidates")
            ax.set_xlabel(k.replace(f"{pre}_", "")); ax.set_ylabel("unit-normalised")
            ts.headroom(ax, 1.4)
        axs[0, 0].legend(fontsize=9, loc="upper right")
        fig.suptitle(f"{lab}: MVA features, 1k pilot (signal {summ['signal_truth_matched_candidates']} cand., Zbb {summ['zbb_candidates']} cand. in 1k events)", fontsize=12)
        fig.tight_layout(); ts.save(fig, f"mva_features_{mode}.png", REPO / "presentations/calo_designs_20261205/figures")
    (REPO / "presentations/calo_designs_20261205/mva_pilot_summary.json").write_text(json.dumps(out, indent=1) + "\n")
    for m, v in out.items():
        bad = [k for k, e in v["features"].items() if e.get("signal_nonfinite", 0) > 0 or e.get("zbb_nonfinite", 0) > 0]
        print(m, {k: v[k] for k in v if k != "features"}, "nonfinite:", bad)


if __name__ == "__main__":
    main()
