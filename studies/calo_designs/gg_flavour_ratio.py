#!/usr/bin/env python3
"""BF-ratio and LCDA inverse-moment projection from the all-flavour BDT reach.

The reach JSON contains the Fisher covariance from the 70-bin simultaneous
fit.  This module turns it into the two quantities the PI asked for:

  sigma(R)/R,  R = B(Bs -> gamma gamma) / B(B0 -> gamma gamma)
  sigma(r_lambda)/r_lambda,  r_lambda = lambda_Bd / lambda_Bs

using R = 33.80 r_lambda^2 at leading power, so sigma(r_lambda)/r_lambda =
0.5 sigma(R)/R.  The external f_d/f_s term (9.18% on R) is added in quadrature;
it is not a statistical fit term and is reported separately.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
FRAG_RATIO = 0.0918
RELATION = 33.80


def row(reach, design, scenario="pi0_0p2_eta_1p0"):
    d = reach["designs"][design]
    cut = str(d.get("reference_cut", d.get("best_cut_ratio_precision", d["best_cut_B0"])))
    o = d["cuts"][cut][scenario]
    stat = o.get("sigma_log_ratio")
    if stat is None:
        raise RuntimeError(f"{design}:{cut} has no sigma_log_ratio")
    total = math.hypot(float(stat), FRAG_RATIO)
    return {
        "design": design,
        "cut": float(cut),
        "regime": d.get("reference_regime", ("precision" if float(o["Z_B0"]) >= 5.0 else "limit")),
        "scenario": scenario,
        "Z_B0": float(o["Z_B0"]),
        "Z_Bs": float(o["Z_Bs"]),
        "B0_rel_precision": float(o.get("rel_prec", {}).get("B0", float("nan"))),
        "Bs_rel_precision": float(o.get("rel_prec", {}).get("Bs", float("nan"))),
        "ul_bf_B0": float(o.get("ul_bf_B0", float("nan"))),
        "measurement_regime": ("precision" if float(o["Z_B0"]) >= 5.0 else
                                ("evidence" if float(o["Z_B0"]) >= 3.0 else "limit")),
        "yields": o["yields"],
        "sigma_log_ratio_stat": float(stat),
        "sigma_R_over_R_stat": float(stat),
        "sigma_R_over_R_total": float(total),
        "sigma_r_lambda_over_r_lambda_stat": 0.5 * float(stat),
        "sigma_r_lambda_over_r_lambda_total": 0.5 * float(total),
        "sigma_r_lambda_over_r_lambda_fragmentation": 0.5 * FRAG_RATIO,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reach", required=True)
    ap.add_argument("--old", default=str(REPO / "docs/data/gg_btag_reach_20261212.json"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--fig", required=True)
    ap.add_argument("--designs", nargs="+", default=["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"])
    a = ap.parse_args()
    reach = json.loads(Path(a.reach).read_text())
    old = json.loads(Path(a.old).read_text()) if Path(a.old).exists() else {"points": {}}
    points = {}
    for design in a.designs:
        if design not in reach.get("designs", {}):
            continue
        points[design] = row(reach, design)
    # frozen values from the tag-projection JSON, when the same design exists
    for design, p in points.items():
        key = f"{design}:{p['cut']:g}"
        op = old.get("points", {}).get(key)
        if op:
            p["old_frozen"] = op.get("frozen")
            p["old_tagged"] = op.get("tagged")
    out = {
        "schema_version": 1,
        "name": "gg_flavour_ratio_20261212",
        "status": "frozen_all_flavour_precision_reference_20261212",
        "reference": {"selection": "per-design minimum sigma(ln(Bs/B0)) at Z(B0)>=5; otherwise maximum Z(B0)",
                      "source_reach": a.reach},
        "inputs": {"reach": a.reach, "old_tag_projection": a.old},
        "relation": {"R": "B(Bs->gg)/B(B0->gg)", "leading_power_R_over_rlambda2": RELATION,
                     "sigma_rlambda_relative": "0.5*sigma_log_R", "external_fd_fs_on_R": FRAG_RATIO},
        "points": points,
        "limitations": [
            "All values are expected Asimov projections, not measurements.",
            "The statistical term is the Fisher covariance of the 70-bin fit; no detector, background-shape, tag calibration or theory nuisance is included.",
            "The 9.18% f_d/f_s term is external and is added in quadrature; it is not a fit uncertainty.",
            "The leading-power R=33.80 r_lambda^2 relation has subleading corrections (5-10% scale on r_lambda), not an independent Gaussian.",
            "The all-flavour model is applied to the nominal Delphes features for every design; detector-response and design-specific tag calibration are not regenerated.",
        ],
    }
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    plot(out, a.fig)
    print(json.dumps({k: {"cut": v["cut"], "Z_B0": v["Z_B0"], "Z_Bs": v["Z_Bs"],
                          "sigma_R/R": v["sigma_R_over_R_total"],
                          "sigma_rl/rl": v["sigma_r_lambda_over_r_lambda_total"]} for k, v in points.items()}, indent=1))
    print("wrote", a.out, "and", a.fig)


def plot(out, path):
    pts = list(out["points"].values())
    x = np.arange(len(pts))
    lab = {"nominal": "nominal", "idea_delphes": "IDEA towers", "idea_crystal": "IDEA crystal",
           "cld": "CLD", "allegro": "ALLEGRO", "grainita": "GRAiNITA", "best": "best"}
    labels = [lab.get(p['design'], p['design']) for p in pts]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for j, (key, lab, color) in enumerate((
            ("sigma_R_over_R_stat", "stat", "#9ecae1"),
            ("sigma_R_over_R_total", "stat + f_d/f_s", "#1f77b4"))):
        axs[0].bar(x + (j - 0.5) * 0.38, [100 * p[key] for p in pts], 0.36, color=color, label=lab)
    axs[0].set_ylabel(r"$\sigma(R_{\gamma\gamma})/R_{\gamma\gamma}$ [%]")
    axs[0].set_title("BF-ratio precision")
    for j, (key, lab, color) in enumerate((
            ("sigma_r_lambda_over_r_lambda_stat", "stat", "#c7e9c0"),
            ("sigma_r_lambda_over_r_lambda_total", "stat + f_d/f_s", "#31a354"))):
        axs[1].bar(x + (j - 0.5) * 0.38, [100 * p[key] for p in pts], 0.36, color=color, label=lab)
    axs[1].set_ylabel(r"$\sigma(r_\lambda)/r_\lambda$ [%]")
    axs[1].set_title(r"LCDA inverse-moment ratio $r_\lambda=\lambda_{B_d}/\lambda_{B_s}$")
    for ax in axs:
        ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=9, rotation=15, ha="right")
        ax.grid(axis="y", alpha=0.2); ax.legend(frameon=False, fontsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle("Expected Tera-Z precision, all-flavour BDT, nominal Delphes tag inputs", fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=160); plt.close(fig)


if __name__ == "__main__":
    main()
