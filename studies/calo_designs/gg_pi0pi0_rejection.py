#!/usr/bin/env python3
"""Reproducible B0 -> pi0 pi0 rejection-requirement stress test for B0 -> gamma gamma.

This is the script behind the ``B0 -> pi0 pi0: rejection requirement`` slide.
It uses the same frozen all-flavour candidate cache, production normalisation,
reference working points and profile-likelihood model as ``gg_sm_reach.py``.
For each design it reports:
  * the frozen veto-selected Z(B0) with the nominal fixed pi0pi0 yield;
  * Z(B0) when the entire pi0pi0 component is removed;
  * the maximum fixed pi0pi0 scale that still keeps Z(B0) >= 5;
  * the same quantities without the named pi0/eta veto;
  * the forced B0 -> pi0 pi0 pair merge/resolve/veto fractions for the design;
  * an illustrative veto-scaled pi0pi0 scenario using the forced pair fraction.

The last scenario is a stress test, not a measured signal-efficiency correction:
the frozen fit deliberately leaves pi0pi0 veto-unscaled as a conservative fixed
peaking background.  The output also records the exact reference cuts and the
comparison with docs/data/gg_sm_reach_20261212.json.

Usage:
  env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
      studies/calo_designs/gg_pi0pi0_rejection.py \
      --out docs/data/gg_pi0pi0_rejection_20261218.json \
      --fig studies/calo_designs/figures/gg_pi0pi0_rejection_20261218.png
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import gg_neutral_veto_power as nvp  # noqa: E402
import gg_sm_reach as gsr  # noqa: E402

DEFAULT_CANDS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_flavour_reach_20261212/cands.parquet"
DEFAULT_REACH = REPO / "docs/data/gg_sm_reach_20261212.json"
DEFAULT_NEUTRAL = REPO / "docs/data/gg_neutral_veto_power_20261216.json"
DEFAULT_OUT = REPO / "docs/data/gg_pi0pi0_rejection_20261218.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_pi0pi0_rejection_20261218.png"
DESIGN_ORDER = ["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
BF_SCALES = [0.5, 1.0, 2.0, 5.0]


def _weighted_background(df, a, meta):
    """Build the weighted Z background exactly as gg_sm_reach.analyze."""
    ref = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    nz = ref["N_Z"]
    ev = meta["events"]
    n_eff_zbb = ev["zbb_soft|zbb"] + 0.25 * ev["zbb_slice|zbb"]
    w_soft = nz * ref["B_Zbb"] / n_eff_zbb
    bf_zqq = {"zcc": ref["B_Zcc"], "zss": ref["B_Zss"], "zud": ref["B_Zud"]}
    reach = json.loads(Path(getattr(a, "reach", DEFAULT_REACH)).read_text())
    heldout = reach["inputs"].get("zqq_split") == "heldout"   # as in the reach: BDT training events left out
    w_zqq = {s: nz / (ev[f"zqq|{s}"] * (0.5 if heldout else 1.0)) * bf_zqq[s] for s in bf_zqq if ev.get(f"zqq|{s}")}
    z = df[df.kind != "signal"].copy()
    if heldout:
        z = z[~gsr.light_trained_flag(z)].copy()
    z["w"] = gsr.slice_weight_of(reach) * w_soft
    z.loc[z.kind == "zbb_soft", "w"] = w_soft
    for s, w in w_zqq.items():
        z.loc[(z.kind == "zqq") & (z["sample"] == s), "w"] = w
    return z, w_soft, ref


def _components(df, z, reach_cfg, design, cut, ref, meta):
    """Return (comps, yields, info) for one design/cut at nominal pi0pi0."""
    sig = df[df.kind == "signal"]
    mcol = "mass_nominal" if design == "nominal" else f"mass_{design}"
    if mcol not in sig.columns:
        raise KeyError(mcol)
    lo, hi = gsr.RANGE
    edges = np.arange(lo, hi + 1e-9, 0.02)
    ev = meta["events"]
    nz = ref["N_Z"]
    n_b0 = nz * ref["B_Zbb"] * ref["two_b_hadrons"] * ref["f_d"]["value"]
    n_bs = nz * ref["B_Zbb"] * ref["two_b_hadrons"] * ref["f_s"]["value"]
    bpi = ref["modes"]["B0_pi0pi0"]["value"] * ref["B_pi0_gg"]["value"] ** 2
    comps, yields, info = [], [], {}

    for sample, ngen, npart in (
        ("bd2gammagamma", n_b0, "B0"),
        ("bs2gammagamma", n_bs, "Bs"),
    ):
        g = sig[(sig["sample"] == sample) & (sig.truth == 1) & (sig.score > cut)]
        inr = g[(g[mcol] > lo) & (g[mcol] < hi)]
        eff = inr.groupby(["file", "event"]).ngroups / ev[f"signal|{sample}"]
        tpl, shape = gsr.dscb_template(inr[mcol].to_numpy(), edges)
        comps.append(tpl)
        yields.append(ngen * gsr.BF[sample] * eff)
        info[sample] = {"eff": float(eff), "sigma_mev": 1000 * shape["sigma"],
                        "mu_gev": shape["mu"], "n_fit": shape["n_fit"]}

    # Background shape and normalisation: same data-driven model as gg_sm_reach.
    zz = z[z.score > cut]
    zin = zz[(zz.mass_nominal > lo) & (zz.mass_nominal < hi)]
    n_raw = int(len(zin))
    n_bkg = float(zin.w.sum())
    bt = np.zeros(len(edges) - 1)
    slope, raw_fl, exp_fl = {}, {}, {}
    for fl in ("zbb", "zcc", "zss", "zud"):
        f = zz[(zz["sample"] == fl) & (zz.mass_nominal > lo) & (zz.mass_nominal < hi)]
        if not len(f):
            continue
        t, slope[fl] = gsr.expo_template(f.mass_nominal.to_numpy(), f.w.to_numpy(), edges)
        bt += t * f.w.sum()
        raw_fl[fl] = int(len(f))
        exp_fl[fl] = float(f.w.sum())
    if bt.sum() > 0:
        bt /= bt.sum()
    if n_raw < 3:
        # Same fallback as gg_sm_reach: one-sided 90% CL bound on zero raw.
        n_bkg = 2.3 * max([x for x in exp_fl.values()] or [1.0])
    comps.append(bt)
    yields.append(n_bkg)
    info["zbb"] = {"raw": n_raw, "expected": n_bkg, "slope": slope,
                   "raw_by_flavour": raw_fl, "expected_by_flavour": exp_fl,
                   "mc_limited": n_raw < 3}

    p = sig[(sig["sample"] == "bd2pi0pi0") & (sig.score > cut)]
    pin = p[(p[mcol] > lo) & (p[mcol] < hi)]
    n_pk = n_b0 * bpi * pin.groupby(["file", "event"]).ngroups / ev["signal|bd2pi0pi0"]
    comps.append(gsr.limit_reach.smooth_template(pin[mcol].to_numpy(), edges)
                 if len(pin) else np.zeros(len(edges) - 1))
    yields.append(float(n_pk))
    info["pi0pi0"] = {"raw": int(len(pin)), "expected": float(n_pk)}
    return comps, yields, info


def _metrics(comps, yields, ref, veto_keep, bf_scale=1.0, pi0pi0_scale=1.0, veto=True):
    y = list(yields)
    y[0] *= bf_scale
    y[3] *= pi0pi0_scale
    if veto:
        y[0] *= veto_keep["signal_kept"]["bd2gammagamma"]
        y[1] *= veto_keep["signal_kept"]["bs2gammagamma"]
        y[2] *= veto_keep["zbb_kept"]
    out = gsr.asimov(comps, y)
    out["yields"] = {"B0": float(y[0]), "Bs": float(y[1]), "zbb": float(y[2]),
                     "pi0pi0": float(y[3])}
    out["ul_bf_B0"] = out["ul_events_B0"] / max(y[0] / gsr.BF["bd2gammagamma"], 1e-30)
    out["rel_prec"] = {"B0": float(out["sigma_N"]["B0"] / max(y[0], 1e-30)),
                       "Bs": float(out["sigma_N"]["Bs"] / max(y[1], 1e-30))}
    return out


def _max_scale(comps, yields, ref, veto_keep, bf_scale=1.0, veto=True, target=5.0):
    def f(s):
        return _metrics(comps, yields, ref, veto_keep, bf_scale, s, veto)["Z_B0"] - target
    f0 = f(0.0)
    if f0 < 0:
        return 0.0, False
    hi = 1.0
    while f(hi) >= 0 and hi < 1e12:
        hi *= 2.0
    if f(hi) >= 0:
        return None, False
    return float(brentq(f, 1e-9, hi, xtol=1e-8, rtol=1e-8)), True


def _forced_pair_response(designs_cfg, forced_file, n_events=3000):
    """Per-design forced B0->pi0pi0 pair response from the same generator input."""
    pairs = nvp.load_truth_pairs(str(forced_file), pdgs=(111,), n=n_events)
    out = {}
    for name, cfg in designs_cfg.items():
        if name not in DESIGN_ORDER or name == "nominal":
            continue
        rng = np.random.default_rng(20261218)
        sm = nvp.smear_pairs(pairs, cfg, rng)
        n = int(len(pairs["E"]))
        out[name] = {
            "n_pairs": n,
            "accepted_fraction": float(pairs["accepted"].mean()) if n else None,
            "merged_fraction_all": float(sm["merged"].mean()) if n else None,
            "resolved_fraction_all": float(sm["resolved"].mean()) if n else None,
            "pair_reconstructed_fraction_all": float(sm["pair_reco"].mean()) if n else None,
            "vetoable_fraction_all": float(sm["vetoable"].mean()) if n else None,
            "vetoable_fraction_among_accepted": (
                float(sm["vetoable"].sum() / max(pairs["accepted"].sum(), 1))
                if n else None),
        }
    return out


def _plot(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ds = DESIGN_ORDER
    x = np.arange(len(ds))
    fig, ax = plt.subplots(figsize=(9.5, 4.2))
    cur = [res["designs"][d]["baseline"]["Z_B0"] for d in ds]
    zero = [res["designs"][d]["baseline"]["Z_B0_pi0pi0_zero"] for d in ds]
    novel = [res["designs"][d]["no_veto"]["Z_B0_pi0pi0_zero"] for d in ds]
    ax.bar(x - 0.24, cur, 0.23, label="veto, nominal pi0pi0", color="#888888")
    ax.bar(x, zero, 0.23, label="veto, pi0pi0 = 0", color="#1f77b4")
    ax.bar(x + 0.24, novel, 0.23, label="no veto, pi0pi0 = 0", color="#d62728")
    ax.axhline(5.0, color="k", ls="--", lw=1.2, label="5 sigma")
    ax.set_xticks(x)
    ax.set_xticklabels([d.replace("_", " ") for d in ds], rotation=25, ha="right")
    ax.set_ylabel("Asimov Z(B0)")
    ax.set_title("B0 -> pi0 pi0 rejection stress (SM B0 -> gamma gamma)")
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--cands", default=DEFAULT_CANDS)
    p.add_argument("--reach", default=str(DEFAULT_REACH))
    p.add_argument("--neutral", default=str(DEFAULT_NEUTRAL))
    p.add_argument("--forced", default=str(
        REPO / "outputs/studies/b2gammagamma_v5_calo_100k/stage0/bd2pi0pi0/chunks/"
        "bd2pi0pi0_nev100000_chunk0_IDEA_edm4hep.root"))
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.add_argument("--fig", default=str(DEFAULT_FIG))
    a = p.parse_args()
    gsr.limit_reach = __import__("limit_reach")
    sys.path.insert(0, str(HERE))

    reach = json.loads(Path(a.reach).read_text())
    neutral = json.loads(Path(a.neutral).read_text())
    meta = json.loads(Path(a.cands + ".meta.json").read_text())
    df = pd.read_parquet(a.cands)
    z, w_soft, ref = _weighted_background(df, a, meta)
    table = json.loads((REPO / "config/calo_designs_v3.json").read_text())["designs"]
    designs_cfg = {d["name"]: d for d in table}
    forced = _forced_pair_response(designs_cfg, a.forced)

    veto_all = json.loads((REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json").read_text())["configs"]
    ev = meta["events"]
    nz = float(ref["N_Z"])
    n_eff_zbb = ev["zbb_soft|zbb"] + 0.25 * ev["zbb_slice|zbb"]
    zbb_rows_read = ev["zbb_soft|zbb"] + ev["zbb_slice|zbb"]
    scales = {"1e12": 1.0e12 / nz, "6e12": 1.0, "10e12": 10.0e12 / nz}

    def scale_yields(y):
        keys = ("B0", "Bs", "zbb", "pi0pi0")
        return {label: {k: float(y.get(k, 0.0) * factor) for k in keys}
                for label, factor in scales.items()}

    out = {
        "name": "gg_pi0pi0_rejection_20261218",
        "description": __doc__.split("Usage")[0].strip(),
        "inputs": {
            "cands": a.cands, "meta": meta, "reach": a.reach, "neutral": a.neutral,
            "forced": a.forced, "forced_events_used": 3000,
            "box": "profile-likelihood Asimov Z(B0) from gg_sm_reach.asimov",
            "pi0pi0_reference_yield": "fixed PDG normalisation, not veto-scaled",
            "bf_scales": BF_SCALES,
            "forced_pair_note": "per-pi0 pair truth response; not an event-level "
                                "B0->pi0pi0 selection efficiency",
        },
        "normalization": {
            "N_Z_frozen": nz,
            "N_Z_10e12_literal": 1.0e13,
            "N_Z_1e12": 1.0e12,
            "N_Z_scale_from_frozen": scales,
            "N_Z_note": "frozen config uses N_Z=6e12; '10e12' is literal 1e13 "
                        "and scales by 10/6; '1e12' scales by 1/6",
            "B_Zbb": ref["B_Zbb"],
            "N_Z_B_Zbb": nz * ref["B_Zbb"],
        },
        "event_accounting": {
            "files_total": meta["files"],
            "zbb_slice_rows": ev["zbb_slice|zbb"],
            "zbb_soft_rows": ev["zbb_soft|zbb"],
            "zbb_rows_read": zbb_rows_read,
            "zbb_effective_events": n_eff_zbb,
            "zqq_effective_events": {fl: ev.get(f"zqq|{fl}", 0)
                                     for fl in ("zcc", "zss", "zud")},
            "signal_generated": {s: ev.get(f"signal|{s}", 0)
                                 for s in ("bd2gammagamma", "bs2gammagamma", "bd2pi0pi0")},
            "note": "Zbb slice is the 25% test split of the slice files and carries x4 weight; "
                    "zbb_effective_events is the frozen normalization denominator.",
        },
        "designs": {},
    }
    for design in DESIGN_ORDER:
        if design not in reach["designs"]:
            continue
        cut = float(reach["designs"][design]["reference_cut"])
        comps, yields, info = _components(df, z, reach, design, cut, ref, meta)
        label = gsr.VETO_LABEL[design]
        vc = next(x for x in veto_all[label]["combined"]
                  if x["pi0_t"] == 0.2 and x["eta_t"] == 1.0)
        base = _metrics(comps, yields, ref, vc, 1.0, 1.0, True)
        zero = _metrics(comps, yields, ref, vc, 1.0, 0.0, True)
        no_veto = _metrics(comps, yields, ref, vc, 1.0, 1.0, False)
        no_veto_zero = _metrics(comps, yields, ref, vc, 1.0, 0.0, False)
        max_scale, max_ok = _max_scale(comps, yields, ref, vc, 1.0, True)
        post_fl = {fl: float(v * vc["zbb_kept"])
                   for fl, v in info["zbb"]["expected_by_flavour"].items()}
        raw_fl = dict(info["zbb"]["raw_by_flavour"])
        raw_total = int(info["zbb"]["raw"])
        bkg_total = float(base["yields"]["zbb"])
        if raw_fl and bkg_total > 0:
            rel_stat_total = math.sqrt(sum(
                (post_fl.get(fl, 0.0) ** 2) / raw_fl[fl]
                for fl in raw_fl if raw_fl[fl] > 0)) / bkg_total
        else:
            rel_stat_total = None
        rel_stat_zbb = (1.0 / math.sqrt(raw_fl["zbb"])
                        if raw_fl.get("zbb", 0) > 0 else None)
        needed_eff_10x = 100.0 * n_eff_zbb
        needed_rows_10x = 100.0 * zbb_rows_read
        mc_stats = {
            "raw_fit_survivors_total": raw_total,
            "raw_fit_survivors_by_flavour": raw_fl,
            "relative_mc_stat_total": rel_stat_total,
            "relative_mc_stat_zbb": rel_stat_zbb,
            "expected_weighted_mc_error_total_6e12": (
                rel_stat_total * bkg_total if rel_stat_total is not None else None),
            "expected_weighted_mc_error_zbb_6e12": (
                rel_stat_zbb * post_fl.get("zbb", 0.0)
                if rel_stat_zbb is not None else None),
            "events_for_10x_lower_mc_error": {
                "sample_scale": 100.0,
                "needed_zbb_effective_events": needed_eff_10x,
                "needed_zbb_rows_read": needed_rows_10x,
                "fraction_of_frozen_teraz_zbb_events": needed_eff_10x / (nz * ref["B_Zbb"]),
                "already_processed_fraction_of_frozen_teraz_zbb": n_eff_zbb / (nz * ref["B_Zbb"]),
            },
            "events_for_100x_lower_mc_error": {
                "sample_scale": 10000.0,
                "needed_zbb_effective_events": 10000.0 * n_eff_zbb,
                "fraction_of_frozen_teraz_zbb_events": 10000.0 * n_eff_zbb / (nz * ref["B_Zbb"]),
            },
            "note": "More MC reduces the statistical uncertainty on the Z background estimate "
                    "and the fit-tail shape; it does not reduce the physical background yield. "
                    "A 10x reduction in MC statistical error needs 100x events.",
        }
        zero_summary = {k: zero[k] for k in (
            "Z_B0", "Z_Bs", "sigma_N", "sigma_log_ratio", "r_lambda_stat",
            "ul_events_B0", "ul_bf_B0", "rel_prec", "yields")}
        zero_summary["yields_by_flavour_post_veto"] = post_fl
        zero_summary["scaled_yields"] = scale_yields(zero["yields"])
        max_scale_noveto, max_noveto_ok = _max_scale(comps, yields, ref, vc, 1.0, False)
        bf_scenarios = {}
        for s in BF_SCALES:
            ms, ok = _max_scale(comps, yields, ref, vc, s, True)
            met = _metrics(comps, yields, ref, vc, s, 1.0, True)
            bf_scenarios[str(s)] = {
                "Z_B0": met["Z_B0"], "Z_Bs": met["Z_Bs"],
                "yields": met["yields"],
                "rel_prec": met["rel_prec"],
                "ul_events_B0": met.get("ul_events_B0"),
                "max_pi0pi0_scale_keeping_5sigma": ms,
                "five_sigma_feasible_with_pi0pi0": ok,
            }
        # Diagnostic: use the forced per-pi0 vetoable fraction as an illustrative
        # survival factor for a pi0pi0 candidate; kept separate from the frozen fit.
        forced_d = forced.get(design if design != "nominal" else "idea_delphes", {})
        surv = (1.0 - (forced_d.get("vetoable_fraction_all") or 0.0)
                if forced_d else None)
        pair_scaled = (_metrics(comps, yields, ref, vc, 1.0, max(surv, 0.0), True)["Z_B0"]
                       if surv is not None else None)
        zd = neutral["designs"].get(design if design != "nominal" else "idea_delphes", {})
        zpi = zd.get("pi0", {})
        win20 = zpi.get("windows", {}).get("20", {})
        total_yield = sum(base["yields"].values())
        out["designs"][design] = {
            "reference_cut": cut,
            "veto_label": label,
            "baseline": {
                "Z_B0": base["Z_B0"], "Z_Bs": base["Z_Bs"],
                "yields": base["yields"],
                "total_selected_yield": total_yield,
                "B0_purity": (base["yields"]["B0"] / total_yield if total_yield else None),
                "yields_by_flavour_pre_veto": info["zbb"]["expected_by_flavour"],
                "yields_by_flavour_post_veto": post_fl,
                "zbb_veto_kept": vc["zbb_kept"],
                "Z_B0_pi0pi0_zero": zero["Z_B0"],
                "Z_Bs_pi0pi0_zero": zero["Z_Bs"],
                "rel_prec_pi0pi0_zero": zero["rel_prec"],
                "ul_bf_B0_pi0pi0_zero": zero["ul_bf_B0"],
                "pi0pi0_zero": zero_summary,
                "scaled_yields": scale_yields(base["yields"]),
                "scaled_yields_pi0pi0_zero": zero_summary["scaled_yields"],
                "scaled_yields_by_flavour": {
                    label: {fl: float(v * factor) for fl, v in post_fl.items()}
                    for label, factor in scales.items()},
                "mc_stats": mc_stats,
                "max_pi0pi0_scale_keeping_5sigma": max_scale,
                "five_sigma_feasible_with_pi0pi0": max_ok,
                "required_rejection_for_5sigma": (
                    max(0.0, 1.0 - max_scale) if max_scale is not None and max_scale < 1.0
                    else 0.0),
            },
            "no_veto": {
                "Z_B0": no_veto["Z_B0"], "yields": no_veto["yields"],
                "Z_B0_pi0pi0_zero": no_veto_zero["Z_B0"],
                "max_pi0pi0_scale_keeping_5sigma": max_scale_noveto,
                "five_sigma_feasible_with_pi0pi0": max_noveto_ok,
            },
            "bf_scenarios": bf_scenarios,
            "neutral_response": {
                "zbb_pi0_merged_fraction_all": zpi.get("merged_fraction_all"),
                "zbb_pi0_resolved_fraction_all": zpi.get("resolved_fraction_all"),
                "zbb_pi0_veto_fraction_window20": win20.get("veto_fraction_all"),
                "forced_pi0_pair": forced_d,
                "forced_pair_vetoable_fraction": forced_d.get("vetoable_fraction_all"),
                "illustrative_survival_after_pair_veto": surv,
                "illustrative_pi0pi0_scaled_Z_B0": pair_scaled,
            },
            "info": info,
        }
        print(f"{design:13s} cut={cut:.4g} Z={base['Z_B0']:.2f} "
              f"Z(pi0=0)={zero['Z_B0']:.2f} maxscale={max_scale} "
              f"no-veto Z={no_veto['Z_B0']:.2f} Z(pi0=0)={no_veto_zero['Z_B0']:.2f} "
              f"forced vetoable={forced_d.get('vetoable_fraction_all')}")

    # Sanity: reproduce the frozen reach baseline within numerical precision.
    checks = {}
    for d, row in out["designs"].items():
        refz = reach["designs"][d]["cuts"][str(row["reference_cut"])]["pi0_0p2_eta_1p0"]["Z_B0"]
        checks[d] = {"script_Z_B0": row["baseline"]["Z_B0"], "frozen_Z_B0": refz,
                     "abs_diff": abs(row["baseline"]["Z_B0"] - refz)}
    out["validation"] = {"baseline_vs_frozen_reach": checks,
                         "max_abs_diff": max(x["abs_diff"] for x in checks.values())}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1, default=float) + "\n")
    _plot(out, Path(a.fig))
    print(f"wrote {a.out}\nwrote {a.fig}")


if __name__ == "__main__":
    main()
