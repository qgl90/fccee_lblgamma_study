#!/usr/bin/env python3
"""Report card-vs-rebuilt-container closure from calo_container_closure_zbb.

Reads the diagnostic ntuple produced by
``analysis/studies/calo_container_closure_zbb.py`` and writes a machine-readable
JSON summary plus a compact comparison figure.  The nominal branch is the
input Delphes IDEA output; the emulated branch is the truth-based rebuilt
ECAL container using the same ``idea_delphes`` design.  The comparison is
statistical (independent deterministic smearing seeds), not an event-by-event
identity check.

Usage:
    env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
        studies/calo_designs/check_calo_container_closure.py \
        --input outputs/analysis/studies/calo_container_closure_zbb_1000.root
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
import uproot
from scipy.stats import ks_2samp

REPO = Path(__file__).resolve().parents[2]


def _tree(path):
    f = uproot.open(str(path))
    names = [k for k in f.keys() if "events" in k]
    if not names:
        raise RuntimeError(f"No events tree in {path}: {f.keys()}")
    return f[names[0]]


def _cat(a, prefix, field):
    values = a[f"{prefix}_{field}"]
    if len(values) == 0:
        return np.asarray([], dtype=float)
    out = [np.asarray(v, dtype=float) for v in values if len(v)]
    return np.concatenate(out) if out else np.asarray([], dtype=float)


def _summary(x):
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return {"n": 0}
    q = np.quantile(x, [0.01, 0.05, 0.1, 0.5, 0.9, 0.95, 0.99])
    return {
        "n": int(x.size),
        "mean": float(np.mean(x)),
        "std": float(np.std(x, ddof=1)) if x.size > 1 else 0.0,
        "median": float(np.median(x)),
        "q01": float(q[0]),
        "q05": float(q[1]),
        "q10": float(q[2]),
        "q50": float(q[3]),
        "q90": float(q[4]),
        "q95": float(q[5]),
        "q99": float(q[6]),
        "min": float(np.min(x)),
        "max": float(np.max(x)),
    }


def _ks(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size == 0 or y.size == 0:
        return {"statistic": None, "pvalue": None}
    r = ks_2samp(x, y)
    return {"statistic": float(r.statistic), "pvalue": float(r.pvalue)}


def _eta_phi_to_unit(eta, phi):
    theta = 2.0 * np.arctan(np.exp(-eta))
    s = np.sin(theta)
    return np.stack([s * np.cos(phi), s * np.sin(phi), np.cos(theta)], axis=1)


def _angular_residual_mrad(eta1, phi1, eta2, phi2):
    good = (eta1 > -900) & (eta2 > -900) & np.isfinite(phi1) & np.isfinite(phi2)
    if not np.any(good):
        return np.asarray([], dtype=float)
    v1 = _eta_phi_to_unit(eta1[good], phi1[good])
    v2 = _eta_phi_to_unit(eta2[good], phi2[good])
    cosang = np.clip(np.sum(v1 * v2, axis=1), -1.0, 1.0)
    return np.arccos(cosang) * 1000.0


def _photon_block(a, prefix):
    e = _cat(a, prefix, "ph_reco_energy")
    te = _cat(a, prefix, "ph_truth_energy")
    eta = _cat(a, prefix, "ph_reco_eta")
    phi = _cat(a, prefix, "ph_reco_phi")
    teta = _cat(a, prefix, "ph_truth_eta")
    tphi = _cat(a, prefix, "ph_truth_phi")
    nmc = _cat(a, prefix, "ph_n_mc")
    good = (te > 0) & np.isfinite(e) & np.isfinite(te)
    rel = (e[good] - te[good]) / te[good]
    ang = _angular_residual_mrad(eta, phi, teta, tphi)
    return {
        "selected_photons": int(e.size),
        "with_truth": int(np.sum(good)),
        "without_truth": int(np.sum(~good)),
        "merged_mc_links_gt1": int(np.sum(nmc > 1)),
        "reco_energy_gev": _summary(e),
        "truth_energy_gev": _summary(te[good]),
        "relative_energy_residual": _summary(rel),
        "angular_residual_mrad": _summary(ang),
    }


def analyse(path, config):
    tree = _tree(path)
    a = tree.arrays(library="np")
    designs = config.get("designs", ["idea_delphes"])
    table = json.loads((REPO / config.get(
        "design_table", "config/calo_designs_v3.json")).read_text())["designs"]
    by_name = {d["name"]: d for d in table}
    nominal = _photon_block(a, "nom")
    nominal_count = int(np.sum(a["nom_selected_input"]))
    nominal_type22 = int(np.sum(a["nom_ph_n_type22"]))
    nominal_cand = _cat(a, "nom", "gg_mass")
    nominal_n_gg = a["nom_n_gg"].astype(int)
    nominal_before_mass = a["nom_n_gg_before_mass_window"].astype(int)
    nominal_before_hemi = a["nom_n_gg_before_hemisphere"].astype(int)

    out = {
        "source": {
            "root": str(path),
            "events": int(tree.num_entries),
            "config": {
                "eta_max": float(config.get("eta_max", 3.0)),
                "gammagamma_mass_min_gev": float(config.get(
                    "gammagamma_mass_min_gev", 4.0)),
                "gammagamma_mass_max_gev": float(config.get(
                    "gammagamma_mass_max_gev", 6.5)),
                "require_same_hemisphere": bool(config.get(
                    "require_same_hemisphere", True)),
            },
            "scope": (
                "Central winter2023 IDEA Z->bb, 1,000 events. Nominal is the "
                "input Delphes card output; emulated is the truth-rebuilt "
                "complete ECAL container using the same design. Independent "
                "deterministic seeds make this a statistical closure, not "
                "event-by-event identity."),
        },
        "nominal": {
            "selected_photons": nominal_count,
            "type22_photons": nominal_type22,
            "candidates_before_mass_window": int(np.sum(nominal_before_mass)),
            "candidates_before_hemisphere": int(np.sum(nominal_before_hemi)),
            "diphoton_candidates_n_gg": int(np.sum(nominal_n_gg)),
            "events_with_diphoton_candidate": int(np.sum(nominal_n_gg > 0)),
            "photon_response": nominal,
            "candidate_mass_gev": _summary(nominal_cand),
        },
        "designs": {},
    }

    for name in designs:
        if name not in by_name:
            raise KeyError(f"Design {name!r} not in design table")
        c = f"calo_"
        pre = f"emu_{name}"
        emu = _photon_block(a, pre)
        emu_sel = int(np.sum(a[f"{c}n_selected_{name}"]))
        emu_clusters = int(np.sum(a[f"{c}n_clusters_{name}"]))
        emu_merged = int(np.sum(a[f"{c}n_merged_{name}"]))
        emu_mc = int(np.sum(a[f"{c}n_mc_photons_{name}"]))
        emu_unmatched = int(np.sum(a[
            f"{c}n_unmatched_reco_photons_{name}"]))
        emu_reco_photons = int(np.sum(a[f"{c}n_reco_photons_{name}"]))
        emu_input_selected = int(np.sum(a[f"{c}n_input_selected_{name}"]))
        emu_type22 = int(np.sum(a[f"{pre}_ph_n_type22"]))
        emu_n_gg = a[f"{pre}_n_gg"].astype(int)
        emu_before_mass = a[f"{pre}_n_gg_before_mass_window"].astype(int)
        emu_before_hemi = a[f"{pre}_n_gg_before_hemisphere"].astype(int)
        emu_cand = _cat(a, pre, "gg_mass")
        diff_sel = emu_sel - nominal_count
        diff_events = (
            a[f"{c}n_selected_{name}"].astype(int) -
            a["nom_selected_input"].astype(int))
        design = by_name[name]

        # Quantitative residual pull (independent-seed approximation).
        rel_n = _cat(a, "nom", "ph_reco_energy")
        rel_tn = _cat(a, "nom", "ph_truth_energy")
        rel_e = _cat(a, pre, "ph_reco_energy")
        rel_te = _cat(a, pre, "ph_truth_energy")
        gn = (rel_tn > 0) & np.isfinite(rel_n) & np.isfinite(rel_tn)
        ge = (rel_te > 0) & np.isfinite(rel_e) & np.isfinite(rel_te)
        rn = (rel_n[gn] - rel_tn[gn]) / rel_tn[gn]
        re = (rel_e[ge] - rel_te[ge]) / rel_te[ge]
        se = math.sqrt(
            (np.var(rn, ddof=1) / rn.size if rn.size > 1 else 0.0) +
            (np.var(re, ddof=1) / re.size if re.size > 1 else 0.0))
        mean_diff = float(np.mean(re) - np.mean(rn)) if rn.size and re.size else None
        pull = float(mean_diff / se) if se > 0 and mean_diff is not None else None

        an = _cat(a, "nom", "ph_reco_eta")
        pn = _cat(a, "nom", "ph_reco_phi")
        atn = _cat(a, "nom", "ph_truth_eta")
        ptn = _cat(a, "nom", "ph_truth_phi")
        ae = _cat(a, pre, "ph_reco_eta")
        pe = _cat(a, pre, "ph_reco_phi")
        ate = _cat(a, pre, "ph_truth_eta")
        pte = _cat(a, pre, "ph_truth_phi")
        ang_n = _angular_residual_mrad(an, pn, atn, ptn)
        ang_e = _angular_residual_mrad(ae, pe, ate, pte)

        entry = {
            "design": design,
            "is_reference_card": bool(name == "idea_delphes"),
            "counts": {
                "emulated_selected_photons": emu_sel,
                "emulated_type22_photons": emu_type22,
                "emulated_reco_photons": emu_reco_photons,
                "emulated_mc_photons": emu_mc,
                "emulated_clusters": emu_clusters,
                "emulated_merged_clusters": emu_merged,
                "emulated_unmatched_reco_photons": emu_unmatched,
                "emulated_input_selected": emu_input_selected,
                "selected_photons_difference": int(diff_sel),
                "selected_photons_ratio": float(emu_sel / nominal_count)
                if nominal_count else None,
                "events_with_selected_diff": int(np.sum(diff_events != 0)),
                "events_with_selected_diff_positive": int(
                    np.sum(diff_events > 0)),
                "events_with_selected_diff_negative": int(
                    np.sum(diff_events < 0)),
                "candidates_before_mass_window": int(
                    np.sum(emu_before_mass)),
                "candidates_before_hemisphere": int(
                    np.sum(emu_before_hemi)),
                "diphoton_candidates_n_gg": int(np.sum(emu_n_gg)),
                "events_with_diphoton_candidate": int(np.sum(emu_n_gg > 0)),
            },
            "photon_response": emu,
            "closure_comparison": {
                "reco_energy_ks": _ks(rel_n[gn], rel_e[ge]),
                "relative_energy_residual_ks": _ks(rn, re),
                "angular_residual_mrad_ks": _ks(ang_n, ang_e),
                "relative_energy_residual_mean_difference": mean_diff,
                "relative_energy_residual_mean_difference_se": se,
                "relative_energy_residual_mean_difference_pull": pull,
            },
            "candidate_mass_gev": _summary(emu_cand),
            "candidate_mass_ks": _ks(nominal_cand, emu_cand),
        }
        out["designs"][name] = entry
    return out


def plot_report(result, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    designs = [d for d in result["designs"]]
    # Reference design is always the one plotted against nominal here.
    name = "idea_delphes" if "idea_delphes" in result["designs"] else designs[0]
    d = result["designs"][name]
    # Re-read arrays only for histograms; keep JSON compact.
    root = result["source"]["root"]
    tree = _tree(root)
    a = tree.arrays(library="np")

    def rel(prefix):
        e = _cat(a, prefix, "ph_reco_energy")
        te = _cat(a, prefix, "ph_truth_energy")
        good = (te > 0) & np.isfinite(e) & np.isfinite(te)
        return (e[good] - te[good]) / te[good]

    def ang(prefix):
        return _angular_residual_mrad(
            _cat(a, prefix, "ph_reco_eta"), _cat(a, prefix, "ph_reco_phi"),
            _cat(a, prefix, "ph_truth_eta"), _cat(a, prefix, "ph_truth_phi"))

    rn, re = rel("nom"), rel(f"emu_{name}")
    an, ae = ang("nom"), ang(f"emu_{name}")
    cn = _cat(a, "nom", "gg_mass")
    ce = _cat(a, f"emu_{name}", "gg_mass")

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))
    ax = axes[0]
    bins = np.linspace(-0.08, 0.08, 41)
    ax.hist(rn, bins=bins, histtype="step", lw=1.8, color="#1f77b4",
            label=f"nominal (N={rn.size})")
    ax.hist(re, bins=bins, histtype="step", lw=1.8, color="#d62728",
            label=f"rebuilt (N={re.size})")
    ax.set_xlabel("(E_reco − E_truth) / E_truth")
    ax.set_ylabel("Selected photons")
    ax.set_title("Photon energy response")
    ax.legend(fontsize=8, frameon=False)

    ax = axes[1]
    abins = np.linspace(0, max(30.0, np.quantile(np.concatenate([an, ae]), 0.99)
                               if an.size and ae.size else 30.0), 41)
    ax.hist(an, bins=abins, histtype="step", lw=1.8, color="#1f77b4",
            label=f"nominal (N={an.size})")
    ax.hist(ae, bins=abins, histtype="step", lw=1.8, color="#d62728",
            label=f"rebuilt (N={ae.size})")
    ax.set_xlabel("Angular residual [mrad]")
    ax.set_ylabel("Selected photons")
    ax.set_title("Photon angular response")
    ax.legend(fontsize=8, frameon=False)

    ax = axes[2]
    mbins = np.linspace(4.0, 6.5, 26)
    ax.hist(cn, bins=mbins, histtype="step", lw=1.8, color="#1f77b4",
            label=f"nominal (N={cn.size})")
    ax.hist(ce, bins=mbins, histtype="step", lw=1.8, color="#d62728",
            label=f"rebuilt (N={ce.size})")
    ax.set_xlabel("m(γγ) [GeV]")
    ax.set_ylabel("Candidate pairs")
    ax.set_title("Candidate mass (broad window)")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", default=str(
        REPO / "outputs/analysis/studies/calo_container_closure_zbb_1000.root"))
    p.add_argument("--config", default=str(
        REPO / "config/calo_container_closure_zbb.json"))
    p.add_argument("--out", default=str(
        REPO / "docs/data/calo_container_closure_zbb_20261217.json"))
    p.add_argument("--plot", default=str(
        REPO / "studies/calo_designs/figures/calo_container_closure_zbb_20261217.png"))
    p.add_argument("--no-plot", action="store_true")
    args = p.parse_args()
    config = json.loads(Path(args.config).read_text())
    result = analyse(Path(args.input), config)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n")
    if not args.no_plot:
        plot_report(result, args.plot)
    n = result["source"]["events"]
    nom = result["nominal"]
    print(f"input={args.input} events={n}")
    print(f"nominal selected={nom['selected_photons']} type22={nom['type22_photons']} "
          f"n_gg={nom['diphoton_candidates_n_gg']} "
          f"cand_events={nom['events_with_diphoton_candidate']}")
    for name, d in result["designs"].items():
        c = d["counts"]
        cc = d["closure_comparison"]
        print(f"{name}: selected={c['emulated_selected_photons']} "
              f"(diff={c['selected_photons_difference']}, "
              f"ratio={c['selected_photons_ratio']:.4f}) "
              f"n_gg={c['diphoton_candidates_n_gg']} "
              f"cand_events={c['events_with_diphoton_candidate']} "
              f"E_resid_KS_p={cc['relative_energy_residual_ks']['pvalue']:.3g} "
              f"ang_KS_p={cc['angular_residual_mrad_ks']['pvalue']:.3g} "
              f"mass_KS_p={d['candidate_mass_ks']['pvalue']:.3g}")
    print(f"wrote {out}")
    if not args.no_plot:
        print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()
