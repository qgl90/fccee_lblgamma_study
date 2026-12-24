#!/usr/bin/env python3
"""Projected B0/Bs reach after an explicit reco-level b-tag efficiency.

The tag is measured on Stage-1 candidates (:mod:`gg_flavour_tag_background`).
This module then scales the *frozen* signal and Z-flavour yields by that
efficiency and re-runs the E5 Fisher/Asimov model with all other nuisances
disabled.  Signal and background shapes are deliberately left at their frozen
templates: this is a named tag-efficiency scenario, not a regenerated
selection or a replacement for the frozen result.
"""
from __future__ import annotations

import argparse
import copy
import json
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gg_simultaneous_fit as e5  # noqa: E402

REPO = HERE.parents[1]
FROZEN = REPO / "docs/data/gg_sm_reach_20261210.json"
TAGS = REPO / "docs/data/gg_flavour_tag_background_20261212.json"
CACHE = Path("/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet")
FRAG_RATIO = 0.0918  # relative f_d/f_s uncertainty used in §6.3 of the study note


def read_point(tag_data, design, cut, threshold):
    """Return efficiency dictionaries for one design/cut."""
    try:
        node = tag_data["by_design_cut"][design][str(cut)]
    except KeyError as exc:
        raise KeyError(f"tag measurement lacks {design}:{cut}") from exc
    t = str(threshold)
    bg = {}
    bg_used = {}
    for fl in ("zbb", "zcc", "zss", "zud"):
        x = node["background"][fl]
        eff = float(x["eff_other"][t])
        bg[fl] = eff
        # A zero surviving row is an MC upper bound, not a physical zero.
        bg_used[fl] = eff if eff > 0.0 else min(1.0, 3.0 / max(int(x["rows_before"]), 1))
    sig = {s: float(node["signal"][s]["eff"][t]) for s in ("bd2gammagamma", "bs2gammagamma")}
    pi0 = float(node["pi0pi0"]["eff_other"][t])
    return bg, bg_used, sig, pi0


def scaled_point(point, bg, sig, pi0):
    """Scale yields, keeping frozen templates and shape parameters."""
    q = copy.deepcopy(point)
    for fl, eff in bg.items():
        q.z[fl]["expected"] *= eff
        q.z[fl]["raw"] = int(round(q.z[fl]["raw"] * eff))
    q.z_total = float(sum(v["expected"] for v in q.z.values()))
    q.z_raw_total = int(round(q.z_raw_total * max(bg.values(), default=0.0)))
    q.z_mc_limited = False
    for s, eff in sig.items():
        q.signal[s]["yield"] *= eff
        q.signal[s]["eff"] *= eff
    q.pi0pi0["yield"] *= pi0
    return q


def run_point(frame, meta, ref, design, cut, veto, tag_data, threshold, scenario):
    p = e5.reconstruct_point(frame, meta, ref, design, cut, veto)
    bg, bg_used, sig, pi0 = read_point(tag_data, design, cut, threshold)
    q = scaled_point(p, bg_used, sig, pi0)
    cfg = lambda name: e5.ModelConfig(groups=(), z_total="free", priors=e5.PriorConfig(), name=name)
    def summary(point, name):
        m = e5.Model(e5.model_inputs(point, scenario, ref), cfg(name))
        y = dict(zip(("B0", "Bs", "Z_total", "pi0pi0"), point.yields(scenario)))
        return e5.asimov_summary(m, y, profile_intervals=False, profile_ul_fit=False), y
    base, yb = summary(p, "frozen")
    tagged, yt = summary(q, "btag")
    out = {"design": design, "cut": float(cut), "scenario": scenario, "threshold": threshold,
           "tag_efficiency": {"background": bg, "background_used_conservative": bg_used,
                              "signal": sig, "pi0pi0": pi0},
           "yields_after_veto": {"frozen": yb, "tagged": yt},
           "frozen": base, "tagged": tagged}
    for name, sm in (("frozen", base), ("tagged", tagged)):
        out[name]["sigma_log_ratio"] = sm["signal_strength_covariance"]["sigma_log_Bs_over_B0"]
        out[name]["sqrt_ratio_fragmentation_only"] = FRAG_RATIO
        out[name]["sqrt_ratio_total"] = math.sqrt(out[name]["sigma_log_ratio"] ** 2 + FRAG_RATIO ** 2)
        out[name]["r_lambda_stat"] = 0.5 * out[name]["sigma_log_ratio"]
        out[name]["r_lambda_total"] = 0.5 * out[name]["sqrt_ratio_total"]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tags", default=str(TAGS))
    ap.add_argument("--cands", default=str(CACHE))
    ap.add_argument("--frozen-json", default=str(FROZEN))
    ap.add_argument("--reference", default=str(REPO / "config/radiative_bf_reference.json"))
    ap.add_argument("--theory-config", default=str(REPO / "config/gg_b0_bs_theory_20261211.json"))
    ap.add_argument("--veto-json", default=str(REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json"))
    ap.add_argument("--points", nargs="+", default=["nominal", "idea_crystal", "best", "allegro", "grainita"])
    ap.add_argument("--threshold", type=float, default=0.5)
    ap.add_argument("--scenario", choices=("none", "pi0_0p2_eta_1p0"), default="pi0_0p2_eta_1p0")
    ap.add_argument("--out", required=True)
    ap.add_argument("--fig", required=True)
    a = ap.parse_args()

    tag_data = json.loads(Path(a.tags).read_text())
    frame = pd.read_parquet(a.cands)
    meta = json.loads((Path(str(a.cands) + ".meta.json")).read_text())
    ref = e5.load_reference(a.reference, a.theory_config)
    frozen = json.loads(Path(a.frozen_json).read_text())
    out = {"schema_version": 1, "name": "gg_btag_reach_20261212",
           "status": "tag_efficiency_scaled_frozen_templates_not_a_new_selection",
           "threshold": a.threshold, "scenario": a.scenario,
           "tag_input": str(a.tags), "frozen_input": str(a.frozen_json),
           "ratio_convention": "sigma_log_R = first-order ln(Bs/B0) strength error; "
                               "r_lambda=0.5*sigma_log_R; total adds 9.18% f_d/f_s in quadrature",
           "points": {}, "limitations": [
               "Signal and Z-flavour shapes remain the frozen templates; only yields are scaled.",
               "The tag is measured at the same BDT cut but without the pi0/eta veto; veto factors are then applied.",
               "This is an Asimov Fisher projection, not a regenerated Delphes selection or a frozen result.",
               "The fragmentation 9.18% term is external and is reported separately from the statistical term.",
               "No Z-flavour correlation, response or peaking-background nuisance is included in this projection.",
           ]}
    for spec in a.points:
        if ":" in spec:
            design, cut = spec.split(":", 1)
            cut = float(cut)
        else:
            design = spec
            cut = float(frozen["designs"][design]["best_cut_B0"])
        veto = e5.veto_factors(design, a.veto_json) if a.scenario != "none" else {"bd2gammagamma": 1.0, "bs2gammagamma": 1.0, "zbb": 1.0}
        key = f"{design}:{cut:g}"
        out["points"][key] = run_point(frame, meta, ref, design, cut, veto, tag_data, a.threshold, a.scenario)
        r = out["points"][key]
        print(f"{key:24s} Z0 {r['frozen']['Z_B0']:.3f} -> {r['tagged']['Z_B0']:.3f}   "
              f"ZBs {r['frozen']['Z_Bs']:.2f} -> {r['tagged']['Z_Bs']:.2f}   "
              f"sigma(r_lambda) {r['frozen']['r_lambda_total']*100:.1f}% -> {r['tagged']['r_lambda_total']*100:.1f}%")
    Path(a.out).write_text(json.dumps(out, indent=1))
    plot(out, a.fig)
    print(f"wrote {a.out} and {a.fig}")


def plot(d, path):
    rows = list(d["points"].values())
    labels = [f"{r['design']}\n@{r['cut']:g}" for r in rows]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for j, (key, color) in enumerate((("frozen", "0.65"), ("tagged", "C0"))):
        ax[0].bar(x + (j - 0.5) * 0.38, [r[key]["r_lambda_total"] * 100 for r in rows], 0.36,
                  label="frozen" if j == 0 else f"tag > {d['threshold']:g}", color=color)
    ax[0].set_xticks(x); ax[0].set_xticklabels(labels, fontsize=8)
    ax[0].set_ylabel(r"$\sigma(r_\lambda)$ [%]"); ax[0].legend(frameon=False)
    for j, (key, color) in enumerate((("frozen", "0.65"), ("tagged", "C0"))):
        ax[1].bar(x + (j - 0.5) * 0.38, [r[key]["Z_B0"] for r in rows], 0.36,
                  label="frozen" if j == 0 else f"tag > {d['threshold']:g}", color=color)
    ax[1].axhline(5, color="k", ls="--", lw=1); ax[1].set_ylabel(r"$Z(B^0)$")
    ax[1].set_xticks(x); ax[1].set_xticklabels(labels, fontsize=8); ax[1].legend(frameon=False)
    for a in ax: a.grid(axis="y", alpha=0.2)
    fig.tight_layout(); fig.savefig(path, dpi=160); plt.close(fig)


if __name__ == "__main__":
    main()
