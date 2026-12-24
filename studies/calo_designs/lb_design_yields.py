#!/usr/bin/env python3
"""Normalised Lambda_b -> Lambda gamma yields and feed-down contamination per
v3 calorimeter design.

The signal and the two Lambda_b feed-downs are read from the completed 100k v3
Stage-2 campaign.  The common v5 selection is applied first (nominal mass,
Lambda window and Armenteros K0S veto) and the frozen BDT cut 0.9968377; the
design only changes the reconstructed diphoton four-vectors.  Expected yields
use the frozen production weights.  Z->bb/cc/ss are quoted from the frozen
nominal production because no design-dependent Z->qq v3 Stage-2 campaign
exists; this limitation is explicit in the output JSON.

Usage:
  python3 studies/calo_designs/lb_design_yields.py \
    --out-dir outputs/studies/lbgamma_v5_calo_v3_100k/design_yields
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
sys.path.insert(0, str(REPO / "studies/calo_designs"))

import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

STAGE2 = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/lbgamma_v5_calo_v3_100k/stage2")
PROD = REPO / "outputs/studies/lbgamma_v5_production_20261007/yields/lambda3_arm_narrow.json"
DESIGNS = [d["name"] for d in json.loads((REPO / "config/calo_designs_v3.json").read_text())["designs"]]
CUT = 0.9968377223398316
WINDOW = (5.4, 5.9)
LABEL = {"nominal": "Delphes IDEA nominal", "idea_delphes": "IDEA Delphes towers",
         "idea_crystal": "IDEA crystal 10 mm", "cld": "CLD Si-W 5 mm",
         "allegro": "ALLEGRO LAr 5 mm", "grainita": "GRAiNITA 10 mm",
         "best": "best case 5 mm", "cld_ang4": "CLD 4 mrad", "cld_ang0p8": "CLD 0.8 mrad",
         "allegro_ang4": "ALLEGRO 4 mrad", "allegro_ang0p8": "ALLEGRO 0.8 mrad"}
COLOR = {"nominal": "black", "idea_delphes": "#555555", "idea_crystal": "#1f5fa8",
         "cld": "#e6a23c", "allegro": "#3a9d5d", "grainita": "#8e44ad",
         "best": "#c0392b", "cld_ang4": "#f0c987", "cld_ang0p8": "#b07a1a",
         "allegro_ang4": "#8fd1a6", "allegro_ang0p8": "#1f6b3a"}


def width(m):
    m = np.asarray(m, dtype=float)
    m = m[np.isfinite(m) & (m > 4.5) & (m < 6.5)]
    if len(m) < 20:
        return {"n": int(len(m)), "median_gev": None, "width_gev": None}
    q25, q50, q75 = np.percentile(m, [25, 50, 75])
    return {"n": int(len(m)), "median_gev": float(q50),
            "width_gev": float((q75 - q25) / 1.35)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=REPO / "outputs/studies/lbgamma_v5_calo_v3_100k/design_yields")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    tables.BRANCHES = tables.BRANCHES + [
        f"lb_mass_calo_{d}" for d in DESIGNS if f"lb_mass_calo_{d}" not in tables.BRANCHES] + \
        [f"lb_gamma_vetomass_calo_{d}" for d in DESIGNS if f"lb_gamma_vetomass_calo_{d}" not in tables.BRANCHES]
    print("loading Stage-2 samples", flush=True)
    frames, infos = {}, {}
    for key in ("signal", "lambda_eta", "lambda_pi0"):
        f, info = tables.load_sample(key, stage2_dir=STAGE2, workers=args.workers)
        frames[key], infos[key] = f, info
        print(key, info, flush=True)
    prod = json.loads(PROD.read_text())
    prod_expected = {k: float(v["expected"]) for k, v in prod["samples"].items()}
    num, _ = tables.weights_per_generated_event()
    result = {
        "selection": {"scenario": "lambda3_arm_narrow", "bdt_cut": CUT,
                      "mass_window": list(WINDOW),
                      "stage2_dir": str(STAGE2),
                      "comment": "design changes only lb_mass_calo_*; selection and BDT are nominal"},
        "created": _dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "repo_revision": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip(),
        "command": "myenv/bin/python studies/calo_designs/lb_design_yields.py --workers 8",
        "inputs": {"stage2_dir": str(STAGE2), "stage2_samples": {k: infos[k] for k in ("signal", "lambda_eta", "lambda_pi0")}},
        "veto_applied": False,
        "designs": DESIGNS,
        "nominal_frozen_production": {"file": str(PROD), "samples": prod_expected},
        "samples": {},
        "background_limitation": (
            "Z->bb/cc/ss design-dependent yields are not available in this v3 campaign; "
            "the nominal frozen production values are quoted unchanged. Feed-downs "
            "(Lambda pi0/eta) are design-dependent and are measured here."),
    }
    for key, f, info in ((k, frames[k], infos[k]) for k in ("signal", "lambda_eta", "lambda_pi0")):
        sel = scan.selected(f, "lambda3_arm_narrow") & (f.v5_bdt_score > CUT).to_numpy()
        if key == "signal":
            sel &= (f.lb_truth_matched == 1).to_numpy() & f.v5_bdt_split.eq(2).to_numpy()
            frac = info["split_fraction"]["2"]
        else:
            frac = 1.0
        w = f.weight.to_numpy()[sel] / frac
        d = {"stage2": info, "selection_candidates": int(sel.sum()),
             "expected_total_selected": float(w.sum()), "by_design": {}}
        for design in ["nominal"] + DESIGNS:
            m = (f.lb_mass if design == "nominal" else f[f"lb_mass_calo_{design}"]).to_numpy()[sel]
            inwin = (m >= WINDOW[0]) & (m <= WINDOW[1])
            ww = w[inwin]
            d["by_design"][design] = {
                "expected_in_window": float(ww.sum()),
                "raw_in_window": int(inwin.sum()),
                "window_fraction": float(inwin.mean()) if inwin.size else None,
                "lineshape": width(m),
            }
        result["samples"][key] = d
        print(key, "selected", int(sel.sum()), "expected", f"{w.sum():.3g}", flush=True)

    # Ratios and figures.
    sig = result["samples"]["signal"]
    result["by_design"] = {}
    for design in ["nominal"] + DESIGNS:
        s = sig["by_design"][design]["expected_in_window"]
        eta = result["samples"]["lambda_eta"]["by_design"][design]["expected_in_window"]
        pi0 = result["samples"]["lambda_pi0"]["by_design"][design]["expected_in_window"]
        zbb = prod_expected["zbb"]
        zcc = prod_expected["zcc"]
        zss = prod_expected["zss"]
        b = eta + pi0 + zbb + zcc + zss
        def post_veto(key):
            f = frames[key]
            sel = scan.selected(f, "lambda3_arm_narrow") & (f.v5_bdt_score > CUT).to_numpy()
            if key == "signal":
                sel &= (f.lb_truth_matched == 1).to_numpy() & f.v5_bdt_split.eq(2).to_numpy()
            vcol = f"lb_gamma_vetomass_calo_{design}" if design != "nominal" else "lb_gamma_vetomass_calo_idea_delphes"
            vm = f[vcol].to_numpy() * 1000.0
            pass_veto = ~((np.abs(vm - 134.9768) < 20.0) | (np.abs(vm - 547.862) < 50.0))
            frac = info_split = infos[key].get("split_fraction", {}).get("2", 1.0)
            w = f.weight.to_numpy()[sel] / frac
            m = (f.lb_mass if design == "nominal" else f[f"lb_mass_calo_{design}"]).to_numpy()[sel]
            keep = pass_veto[sel] & (m >= WINDOW[0]) & (m <= WINDOW[1])
            return float(w[keep].sum()), float(w.sum())
        sig_v, sig_pre = post_veto("signal")
        eta_v, _ = post_veto("lambda_eta")
        pi0_v, _ = post_veto("lambda_pi0")
        result["by_design"][design] = {
            "signal_expected": s, "feeddown_eta": eta, "feeddown_pi0": pi0,
            "feeddown_total": eta + pi0, "zbb_nominal": zbb, "zcc_nominal": zcc,
            "zss_nominal": zss, "background_total": b,
            "S_over_B": s / b if b else None,
            "S_over_sqrt_S_plus_B": s / np.sqrt(s + b) if s + b > 0 else None,
            "feeddown_over_signal": (eta + pi0) / s if s else None,
            "signal_per_generated": s / num["signal"] if num["signal"] else None,
            "feeddown_eta_per_generated": eta / num["lambda_eta"] if num["lambda_eta"] else None,
            "feeddown_pi0_per_generated": pi0 / num["lambda_pi0"] if num["lambda_pi0"] else None,
            "signal_width_gev": sig["by_design"][design]["lineshape"]["width_gev"],
            "signal_median_gev": sig["by_design"][design]["lineshape"]["median_gev"],
            "eta_width_gev": result["samples"]["lambda_eta"]["by_design"][design]["lineshape"]["width_gev"],
            "eta_median_gev": result["samples"]["lambda_eta"]["by_design"][design]["lineshape"]["median_gev"],
            "pi0_width_gev": result["samples"]["lambda_pi0"]["by_design"][design]["lineshape"]["width_gev"],
            "pi0_median_gev": result["samples"]["lambda_pi0"]["by_design"][design]["lineshape"]["median_gev"],
            "veto_signal": sig_v, "veto_signal_loss": 1.0 - sig_v / sig_pre if sig_pre else None,
            "veto_eta": eta_v, "veto_pi0": pi0_v,
            "veto_feeddown_total": eta_v + pi0_v,
            "veto_background_total": eta_v + pi0_v + zbb + zcc + zss,
            "veto_S_over_B": sig_v / (eta_v + pi0_v + zbb + zcc + zss) if (eta_v + pi0_v + zbb + zcc + zss) else None,
        }
    # Normalised lineshape plot, nominal + six main designs.
    main = ["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8), sharey=True)
    for ax, (key, title, color) in zip(axs, (
            ("signal", r"$\Lambda_b\to\Lambda\gamma$", "black"),
            ("lambda_pi0", r"$\Lambda_b\to\Lambda\pi^0$", "#8c564b"),
            ("lambda_eta", r"$\Lambda_b\to\Lambda\eta$", "#e3a33b"))):
        f = frames[key]
        sel = scan.selected(f, "lambda3_arm_narrow") & (f.v5_bdt_score > CUT).to_numpy()
        if key == "signal":
            sel &= (f.lb_truth_matched == 1).to_numpy() & f.v5_bdt_split.eq(2).to_numpy()
        for design in main:
            m = (f.lb_mass if design == "nominal" else f[f"lb_mass_calo_{design}"]).to_numpy()[sel]
            m = m[(m > 5.1) & (m < 6.1)]
            if len(m) < 20:
                continue
            h, e = np.histogram(m, bins=np.linspace(5.1, 6.1, 61))
            ax.stairs(h / h.sum(), e, color=COLOR[design], lw=2.1 if design == "nominal" else 1.4,
                      ls="--" if design == "idea_delphes" else "-", label=LABEL[design])
        ax.set(xlabel=r"$m(p\pi\gamma)$ [GeV]", title=title)
    axs[0].set_ylabel("unit-normalised candidates")
    axs[0].legend(fontsize=8, frameon=False)
    fig.suptitle("v5 Stage-2, nominal selection/BDT; design changes only the diphoton response")
    fig.tight_layout()
    fig.savefig(args.out_dir / "lb_design_lineshapes_feeddowns.png", dpi=160)
    plt.close(fig)
    (args.out_dir / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["by_design"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
