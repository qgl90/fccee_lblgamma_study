#!/usr/bin/env python3
"""Compare same-event candidate building over the kept calorimeter scenarios.

Reads ntuples produced by ``analysis/studies/calo_container_closure_zbb.py``
with ``config/calo_container_multi_design_zbb.json``.  Each ntuple contains
one nominal branch (the input card output) and one rebuilt-container branch
per design, all on the same events.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot
from scipy.stats import ks_2samp

REPO = Path(__file__).resolve().parents[2]
DEFAULT_ROOTS = {
    "Zbb_reference": "outputs/analysis/studies/calo_container_multi_zbb_1000.root",
    "Bs2gg_reference": "outputs/analysis/studies/calo_container_multi_bs_1000.root",
    "Bd2gg_reference": "outputs/analysis/studies/calo_container_multi_bd_1000.root",
    "Bs2gg_upstream_idea_card": "outputs/analysis/studies/calo_container_multi_bs_upstream_1000.root",
    "Bs2gg_alfa_card": "outputs/analysis/studies/calo_container_multi_bs_alfa_1000.root",
}


def _tree(path):
    f = uproot.open(str(path))
    names = [k for k in f.keys() if "events" in k]
    if not names:
        raise RuntimeError(f"No events tree in {path}: {f.keys()}")
    return f[names[0]]


def _flat(a, prefix, field):
    return np.asarray(ak.to_numpy(ak.flatten(a[f"{prefix}_{field}"])), dtype=float)


def _array(a, name):
    return np.asarray(ak.to_numpy(a[name]), dtype=float)


def _summary(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if not x.size:
        return {"n": 0}
    q = np.quantile(x, [0.16, 0.5, 0.84])
    return {
        "n": int(x.size),
        "mean": float(np.mean(x)),
        "std": float(np.std(x, ddof=1)) if x.size > 1 else 0.0,
        "median": float(np.median(x)),
        "q16": float(q[0]),
        "q84": float(q[2]),
        "half68": float((q[2] - q[0]) / 2.0),
        "min": float(np.min(x)),
        "max": float(np.max(x)),
    }


def _relative_residual(a, prefix):
    e = _flat(a, prefix, "ph_reco_energy")
    te = _flat(a, prefix, "ph_truth_energy")
    good = (te > 0) & np.isfinite(e) & np.isfinite(te)
    return (e[good] - te[good]) / te[good]


def _angular_residual(a, prefix):
    min_eta, min_phi = _flat(a, prefix, "ph_reco_eta"), _flat(a, prefix, "ph_reco_phi")
    true_eta, true_phi = _flat(a, prefix, "ph_truth_eta"), _flat(a, prefix, "ph_truth_phi")
    good = (min_eta > -900) & (true_eta > -900) & np.isfinite(min_phi) & np.isfinite(true_phi)
    if not np.any(good):
        return np.asarray([], dtype=float)
    # same unit-vector formula as check_calo_container_closure.py
    def unit(eta, phi):
        theta = 2.0 * np.arctan(np.exp(-eta))
        s = np.sin(theta)
        return np.stack([s * np.cos(phi), s * np.sin(phi), np.cos(theta)], axis=1)
    v1 = unit(min_eta[good], min_phi[good])
    v2 = unit(true_eta[good], true_phi[good])
    return np.arccos(np.clip(np.sum(v1 * v2, axis=1), -1.0, 1.0)) * 1000.0


def analyse_sample(path, designs):
    tree = _tree(path)
    a = tree.arrays(library="ak")
    def arrays(prefix, field):
        return _flat(a, prefix, field)
    nominal_mass = arrays("nom", "gg_mass")
    nominal_sel = int(round(np.sum(_array(a, "nom_selected_input"))))
    nominal_ngg = int(round(np.sum(_array(a, "nom_n_gg"))))
    nominal_events = int(np.sum(_array(a, "nom_n_gg") > 0))
    nominal_rel = _relative_residual(a, "nom")
    nominal_ang = _angular_residual(a, "nom")
    nominal = {
        "selected_photons": nominal_sel,
        "diphoton_candidates_n_gg": nominal_ngg,
        "events_with_diphoton_candidate": nominal_events,
        "candidate_mass_gev": _summary(nominal_mass),
        "relative_energy_residual": _summary(nominal_rel),
        "angular_residual_mrad": _summary(nominal_ang),
    }
    out = {"root": str(path), "events": int(tree.num_entries),
           "nominal": nominal, "designs": {}}
    for d in designs:
        name = d["name"]
        pre = f"emu_{name}"
        sel = int(round(np.sum(_array(a, f"calo_n_selected_{name}"))))
        ngg = int(round(np.sum(_array(a, f"{pre}_n_gg"))))
        ev = int(np.sum(_array(a, f"{pre}_n_gg") > 0))
        mass = arrays(pre, "gg_mass")
        rel = _relative_residual(a, pre)
        ang = _angular_residual(a, pre)
        ks = (ks_2samp(nominal_mass, mass).pvalue
              if nominal_mass.size and mass.size else None)
        out["designs"][name] = {
            "design": d,
            "selected_photons": sel,
            "selected_photons_ratio_to_nominal": (sel / nominal_sel if nominal_sel else None),
            "selected_photons_difference": sel - nominal_sel,
            "clusters": int(round(np.sum(_array(a, f"calo_n_clusters_{name}")))),
            "merged_clusters": int(round(np.sum(_array(a, f"calo_n_merged_{name}")))),
            "mc_photons": int(round(np.sum(_array(a, f"calo_n_mc_photons_{name}")))),
            "unmatched_input_photons": int(round(np.sum(_array(a, f"calo_n_unmatched_reco_photons_{name}")))),
            "diphoton_candidates_n_gg": ngg,
            "events_with_diphoton_candidate": ev,
            "candidate_count_ratio_to_nominal": (ngg / nominal_ngg if nominal_ngg else None),
            "candidate_mass_gev": _summary(mass),
            "candidate_mass_ks_vs_nominal": {"statistic": float(ks_2samp(nominal_mass, mass).statistic), "pvalue": float(ks)}
            if ks is not None else {"statistic": None, "pvalue": None},
            "relative_energy_residual": _summary(rel),
            "angular_residual_mrad": _summary(ang),
        }
    return out


def plot(result, path):
    samples = result["samples"]
    colour = {
        "idea_delphes": "#1f77b4",
        "idea_crystal": "#d62728",
        "cld": "#2ca02c",
        "allegro": "#9467bd",
        "grainita": "#ff7f0e",
        "best": "#17becf",
    }
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.2))
    bins = np.linspace(4.0, 6.5, 41)
    for ax, sample_name, title in [
        (axes[0], "Bs2gg_reference", "Bs2gg: reference 1k events"),
        (axes[1], "Bd2gg_reference", "Bd2gg: reference 1k events"),
    ]:
        if sample_name not in samples:
            ax.set_visible(False)
            continue
        s = samples[sample_name]
        root = s["root"]
        tree = _tree(root)
        a = tree.arrays(library="ak")
        for pre, label, colour_value, lw in [
            ("nom", "card nominal", "black", 0.9),
        ]:
            m = _flat(a, pre, "gg_mass")
            ax.hist(m, bins=bins, histtype="step", density=True, color=colour_value,
                    lw=lw, ls="--", label=label)
        for name in s["designs"]:
            m = _flat(a, f"emu_{name}", "gg_mass")
            if m.size:
                ax.hist(m, bins=bins, histtype="step", density=True,
                        color=colour.get(name, "gray"), lw=1.2,
                        label=name)
        ax.set_xlabel("m(γγ) [GeV]")
        ax.set_ylabel("Normalized candidates")
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=6, frameon=False, ncol=2)
    ax = axes[2]
    design_names = list(result["design_order"])
    x = np.arange(len(design_names))
    width = 0.36
    for i, (sample_name, label) in enumerate([
        ("Bs2gg_reference", "Bs2gg"), ("Bd2gg_reference", "Bd2gg")
    ]):
        if sample_name not in samples:
            continue
        vals = []
        for name in design_names:
            d = samples[sample_name]["designs"][name]
            vals.append(d["candidate_mass_gev"].get("half68", 0.0) * 1000.0)
        ax.bar(x + (i - 0.5) * width, vals, width, label=label,
               alpha=0.75, color=("#1f77b4" if i == 0 else "#ff7f0e"))
    ax.set_xticks(x)
    ax.set_xticklabels(design_names, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Candidate mass half68 [MeV]")
    ax.set_title("Same-event candidate width", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", default=str(REPO / "config/calo_container_multi_design_zbb.json"))
    p.add_argument("--roots-json", default="", help="optional JSON mapping sample label to root path")
    p.add_argument("--out", default=str(REPO / "docs/data/calo_container_multi_design_20261217.json"))
    p.add_argument("--plot", default=str(REPO / "studies/calo_designs/figures/calo_container_multi_design_20261217.png"))
    args = p.parse_args()
    roots = dict(DEFAULT_ROOTS)
    if args.roots_json:
        roots.update(json.loads(Path(args.roots_json).read_text()))
    config = json.loads(Path(args.config).read_text())
    table = json.loads((REPO / config.get("design_table", "config/calo_designs_v3.json")).read_text())["designs"]
    by_name = {d["name"]: d for d in table}
    design_names = config["designs"]
    designs = [by_name[name] for name in design_names]
    samples = {}
    for label, rel in roots.items():
        path = Path(rel)
        if not path.is_absolute():
            path = REPO / path
        if path.exists():
            samples[label] = analyse_sample(path, designs)
    result = {
        "scope": (
            "Same-event candidate building with the kept v3 calorimeter layouts "
            "(reference IDEA towers, IDEA crystal, CLD, ALLEGRO, GRAiNITA, idealised best). "
            "Nominal is the input card output; rebuilt branches use calo_container_emulation.h. "
            "Only reference IDEA, upstream IDEA and ALFA/GRAiNITA cards exist for direct card comparison; "
            "no ALLEGRO or CLD Delphes card exists in the repository."
        ),
        "config": str(args.config),
        "design_table": str(config.get("design_table", "config/calo_designs_v3.json")),
        "design_order": design_names,
        "samples": samples,
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n")
    plot(result, args.plot)
    for label, s in samples.items():
        print(f"{label}: events={s['events']} nominal_sel={s['nominal']['selected_photons']} "
              f"nominal_ngg={s['nominal']['diphoton_candidates_n_gg']}")
        for name, d in s["designs"].items():
            print(f"  {name:12s} sel={d['selected_photons']:5d} "
                  f"ratio={d['selected_photons_ratio_to_nominal']:.4f} "
                  f"ngg={d['diphoton_candidates_n_gg']:4d} "
                  f"half68={d['candidate_mass_gev'].get('half68', 0)*1000:6.1f} MeV")
    print(f"wrote {out}")
    print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()
