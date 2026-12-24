#!/usr/bin/env python3
"""Post-BDT Z->bb diagnostic plots and numbers for the B0/Bs -> gamma gamma study.

Inputs are frozen study outputs only:
  docs/data/gg_sm_reach_20261212.json
  docs/data/gg_flavour_bdt_20261212.json
  docs/data/gg_central_window_truth_20261218/central_window_truth.json
  docs/data/gg_zbb_truth_links_tight_20261218.json
and the frozen candidate parquet named by gg_sm_reach_20261212.json.
No selection or fit is re-run here; the candidate parquet is used only to
reconstruct the expected Z->bb mass distribution at the published cuts.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import awkward as ak
import numpy as np
import pandas as pd
import uproot

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "docs/data"
FIG = REPO / "studies/calo_designs/figures"

DESIGNS = ["nominal", "idea_crystal", "allegro", "grainita", "best"]
LABELS = {
    "nominal": "nominal IDEA",
    "idea_crystal": "IDEA crystal",
    "allegro": "ALLEGRO",
    "grainita": "GRAiNITA",
    "best": "best",
}
COLORS = {
    "nominal": "#1f4e79",
    "idea_crystal": "#7b3294",
    "allegro": "#1b7837",
    "grainita": "#b26a00",
    "best": "#c51b7d",
}
MASS_B0 = 5.27963
MASS_BS = 5.36692


def design_row(reach, design):
    d = reach["designs"][design]
    cut = min(d["cuts"], key=lambda x: abs(float(x) - float(d["reference_cut"])))
    scenario = d["reference_scenario"]
    return float(cut), d["cuts"][cut][scenario]


def load_candidate_cache(reach):
    path = Path(reach["inputs"]["cands"])
    cols = ["score", "event", "mass_nominal", "kind", "sample", "file"]
    df = pd.read_parquet(path, columns=cols)
    df = df[(df["sample"] == "zbb") & df["kind"].isin(["zbb_soft", "zbb_slice"])].copy()
    w_soft = float(reach["inputs"]["zbb_weight_per_candidate"])
    df["w"] = np.where(df["kind"] == "zbb_slice", reach["inputs"].get("zbb_slice_weight_factor", 4.0) * w_soft, w_soft)
    return df


def plot_expected(reach, cands, outdir):
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8), layout="constrained")
    comps = ["B0", "Bs", "zbb", "pi0pi0"]
    comp_labels = [r"$B^0$", r"$B_s$", r"$Z\to bb$", r"$B^0\to\pi^0\pi^0$"]
    comp_colors = ["#1f4e79", "#7b3294", "#b26a00", "#1b7837"]
    x = np.arange(len(DESIGNS))
    width = 0.18
    scale_1e13 = 1.0e13 / 6.0e12
    for k, (comp, label, col) in enumerate(zip(comps, comp_labels, comp_colors)):
        vals = []
        for d in DESIGNS:
            _, block = design_row(reach, d)
            vals.append(float(block["yields"][comp]) * scale_1e13)
        axes[0, 0].bar(x + (k - 1.5) * width, vals, width, label=label, color=col)
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_xticks(x, [LABELS[d] for d in DESIGNS], rotation=20, ha="right")
    axes[0, 0].set_ylabel("Expected events at $10^{13}$ Z")
    axes[0, 0].set_title("Expected yields at 10$^{13}$ Z (reference working point + veto)")
    axes[0, 0].legend(ncol=2, fontsize=8)
    axes[0, 0].grid(axis="y", alpha=0.25, which="both")

    zvals = [design_row(reach, d)[1]["Z_B0"] for d in DESIGNS]
    b0prec = [100 * design_row(reach, d)[1]["rel_prec"]["B0"] for d in DESIGNS]
    bsprec = [100 * design_row(reach, d)[1]["rel_prec"]["Bs"] for d in DESIGNS]
    axes[0, 1].bar(x - 0.18, zvals, 0.36, color="#4c78a8", label=r"$Z(B^0)$")
    axes[0, 1].axhline(5.0, color="black", ls="--", lw=1)
    axes[0, 1].set_xticks(x, [LABELS[d] for d in DESIGNS], rotation=20, ha="right")
    axes[0, 1].set_ylabel("Asimov significance $Z(B^0)$ at 6$\\times10^{12}$ Z")
    axes[0, 1].set_title("Expected B$^0$ significance (5$\\sigma$ dashed: benchmark only)")
    axes[0, 1].grid(axis="y", alpha=0.25)
    # precision annotations
    for i, (p0, ps) in enumerate(zip(b0prec, bsprec)):
        axes[0, 1].text(i, max(zvals) * 0.96, f"B0 {p0:.1f}%\nBs {ps:.2f}%", ha="center", va="top", fontsize=7)
    axes[0, 1].set_ylim(0, max(max(zvals) * 1.22, 6))

    # dataset bookkeeping: central processed, effective, high-BDT survivors, 10x campaign.
    processed = 438_738_637
    effective = float(reach["inputs"]["zbb_effective_events"])
    raw_tight = 153
    raw_fit = int(((cands.mass_nominal >= 4.6) & (cands.mass_nominal <= 6.0) & (cands.score >= 0.9995)).sum())
    # 10x campaign: attempts and truth-filter retained at the measured lxplus validation rate (7/100000).
    planned_attempts = 10 * processed
    filter_eff = 7.0e-5
    planned_filtered = planned_attempts * filter_eff
    names = ["central\nprocessed", "central\neffective", "fit window\n>0.9995", "tight window\n>0.9995", "10x Zbb\nattempts", "10x after\ntruth filter"]
    vals = [processed, effective, raw_fit, raw_tight, planned_attempts, planned_filtered]
    cols = ["#4c78a8", "#4c78a8", "#f58518", "#f58518", "#72b7b2", "#72b7b2"]
    axes[1, 0].bar(np.arange(len(vals)), vals, color=cols)
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xticks(np.arange(len(vals)), names, rotation=25, ha="right", fontsize=8)
    axes[1, 0].set_ylabel("Events / attempts (log)")
    axes[1, 0].set_title("Background MC bookkeeping (central vs planned 10$\\times$ campaign)")
    axes[1, 0].grid(axis="y", alpha=0.25, which="both")
    for i, v in enumerate(vals):
        axes[1, 0].text(i, v * 1.5, f"{v:.3g}", ha="center", fontsize=7)

    # MC-statistical uncertainty of the high-BDT survivor count.
    n0 = raw_tight
    # 132/153 central high-BDT candidates have at least one direct-B truth link.
    # Use both 86% and 100% as the expected range until the campaign is measured.
    n10_low = 10 * raw_tight * 132.0 / 153.0
    n10_high = 10 * raw_tight
    n10 = n10_low
    stat0 = 100.0 / np.sqrt(n0)
    stat10 = 100.0 / np.sqrt(n10)
    axes[1, 1].bar([0, 1], [stat0, stat10], color=["#e45756", "#54a24b"], width=0.5)
    axes[1, 1].set_xticks([0, 1], ["central\n(153 survivors)", "10$\\times$ filtered\n(expected ~1.3--1.5k)"])
    axes[1, 1].set_ylabel("Poisson statistical uncertainty on survivors [%]")
    axes[1, 1].set_title("Why more Zbb: raw high-BDT survivor statistics")
    axes[1, 1].grid(axis="y", alpha=0.25)
    for i, v in enumerate([stat0, stat10]):
        axes[1, 1].text(i, v + 0.3, f"{v:.1f}%", ha="center")
    axes[1, 1].set_ylim(0, max(stat0, stat10) * 1.25)

    path = outdir / "gg_expected_datasets_20261218.png"
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return {
        "processed_zbb_events": processed,
        "effective_zbb_events": effective,
        "raw_zbb_fit_window_0p9995": raw_fit,
        "raw_zbb_tight_window_0p9995": raw_tight,
        "planned_10x_attempts": planned_attempts,
        "measured_filter_efficiency": filter_eff,
        "planned_filtered_events": planned_filtered,
        "expected_10x_tight_survivors_range": [n10_low, n10_high],
        "raw_survivor_poisson_error_pct": {"central": stat0, "10x": stat10},
        "reference_yields_6e12": {d: design_row(reach, d)[1]["yields"] for d in DESIGNS},
        "reference_yields_1e13": {d: {k: v * scale_1e13 for k, v in design_row(reach, d)[1]["yields"].items()} for d in DESIGNS},
        "reference_Z_B0": {d: design_row(reach, d)[1]["Z_B0"] for d in DESIGNS},
        "reference_rel_prec": {d: design_row(reach, d)[1]["rel_prec"] for d in DESIGNS},
        "campaign": "completed lxhtc cluster 10006805: 220/220 chunks; 4.4B attempts, 313165 retained (7.117e-5), 268596 candidates; fit/tight >0.9995 = 2758/519; zero checksum mismatches",
    }, path


def plot_bdt_curves(bdt, outdir):
    cuts = sorted(float(x) for x in bdt["efficiency_vs_cut"])
    blocks = bdt["efficiency_vs_cut"]
    x = np.array([-np.log10(max(1e-7, 1.0 - c)) for c in cuts])
    fig, ax = plt.subplots(figsize=(9.2, 5.2), layout="constrained")
    series = [("signal", "signal", "#1f4e79", "o")]
    for s, col in [("zbb", "#b26a00"), ("zcc", "#1b7837"), ("zss", "#7b3294"), ("zud", "#c51b7d")]:
        series.append((s, s, col, "s"))
    for name, key, col, marker in series:
        vals = []
        for c in cuts:
            v = blocks[str(c) if str(c) in blocks else f"{c:g}"][name] if name == "signal" else blocks[str(c) if str(c) in blocks else f"{c:g}"][name]["eff"]
            vals.append(v if v > 0 else np.nan)
        ax.plot(x, vals, marker=marker, ms=4, lw=1.5, color=col, label=name.replace("z", "Z->") if name != "signal" else "signal")
    ax.set_yscale("log")
    ax.set_xlabel(r"cut stringency  $-\log_{10}(1-\mathrm{BDT\ cut})$")
    ax.set_ylabel("candidate efficiency")
    ax.set_title("Frozen all-flavour BDT: signal and Z->qq application efficiencies")
    ax.grid(alpha=0.25, which="both")
    ax.legend(ncol=3, fontsize=8)
    for c, label in [(0.4, "0.4"), (0.999, "0.999"), (0.9995, "0.9995"), (0.9998, "0.9998"), (0.9999, "0.9999")]:
        if c in cuts:
            xv = -np.log10(1.0 - c)
            ax.axvline(xv, color="0.5", ls=":", lw=0.8)
            ax.text(xv, 0.02, label, rotation=90, fontsize=7, ha="right", va="bottom", transform=ax.get_xaxis_transform())
    path = outdir / "gg_bdt_efficiency_curves_20261218.png"
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return path


def plot_truth(central, links, outdir):
    rows = central["rows"]
    classes = Counter(r["ancestry_class"] for r in rows)
    order = [c for c, _ in classes.most_common()]
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), layout="constrained")
    axes[0].barh(list(reversed(order)), [classes[c] for c in reversed(order)],
                 color="#4c78a8")
    axes[0].set_xlabel("raw candidates (central Z->bb, BDT > 0.9995)")
    axes[0].set_title("High-BDT Z->bb truth ancestry")
    for i, c in enumerate(reversed(order)):
        axes[0].text(classes[c] + 1, i, str(classes[c]), va="center", fontsize=8)
    axes[0].set_xlim(0, max(classes.values()) * 1.18)

    # mass distribution by class
    class_groups = [("merged-pi0 / unique", "#b26a00"), ("direct B gamma pair", "#7b3294"),
                    ("other / combinatorial", "#4c78a8")]
    # keep the published ancestry labels directly, merge only for readable mass plot
    for label, col, pred in [
        ("misid_or_unmatched", "#b26a00", lambda c: c == "misid_or_unmatched"),
        ("direct_bb", "#7b3294", lambda c: c == "direct_bb"),
        ("other", "#4c78a8", lambda c: c not in ("misid_or_unmatched", "direct_bb")),
    ]:
        vals = [r["mass_gev"] for r in rows if pred(r["ancestry_class"])]
        if vals:
            axes[1].hist(vals, bins=np.linspace(5.17, 5.47, 31), histtype="step", lw=1.8,
                         label=label, color=col)
    for m, lab in [(MASS_B0, "B0"), (MASS_BS, "Bs")]:
        axes[1].axvline(m, color="black", ls="--", lw=0.9)
        axes[1].text(m, axes[1].get_ylim()[1] * 0.93, lab, ha="center", fontsize=8)
    axes[1].set_xlabel(r"$m_{\gamma\gamma}$ [GeV]")
    axes[1].set_ylabel("raw candidates / bin")
    axes[1].set_title("Central high-BDT Z->bb mass (153 candidates)")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.2)

    # truth photon multiplicity and neutral-parent multiplicity in merged clusters
    cats = Counter()
    n_merged = 0
    n_link_total = 0
    for r in links:
        for cl in r.get("reco", []):
            nlink = int(cl.get("n_links", 0))
            n_link_total += nlink
            if nlink <= 1:
                continue
            n_merged += 1
            parents = {tuple(l.get("parent_idx", [])) for l in cl.get("links", [])
                       if l.get("parent_pdgs") and l["parent_pdgs"][0] in (111, 221, -111, -221)}
            cats[(nlink, len(parents))] += 1
    keys = sorted(cats)
    axes[2].bar([f"{n}γ/{p}π0" if p else f"{n}γ/?parent" for n, p in keys],
                [cats[k] for k in keys], color="#54a24b")
    for i, k in enumerate(keys):
        axes[2].text(i, cats[k] + 0.8, str(cats[k]), ha="center", fontsize=8)
    axes[2].set_ylabel("reconstructed clusters")
    axes[2].set_title("Merged high-BDT reco clusters: MC photon links")
    axes[2].tick_params(axis="x", rotation=25)
    axes[2].grid(axis="y", alpha=0.25)
    path = outdir / "gg_zbb_postbdt_truth_20261218.png"
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return {
        "truth_class_counts": dict(classes),
        "truth_links_total_mc_links": n_link_total,
        "merged_clusters": n_merged,
        "merged_cluster_categories": {f"{n}gamma/{p}parent": v for (n, p), v in cats.items()},
    }, path


def plot_mass_spectrum(reach, cands, outdir):
    m = cands[(cands.mass_nominal >= 4.6) & (cands.mass_nominal <= 6.0)].copy()
    fig, ax = plt.subplots(figsize=(9.2, 5.2), layout="constrained")
    bins = np.linspace(4.6, 6.0, 57)
    for cut, col in [(0.9995, "#1f4e79"), (0.9998, "#b26a00"), (0.9999, "#c51b7d")]:
        sel = m[m.score >= cut]
        hist, edges = np.histogram(sel.mass_nominal, bins=bins, weights=sel.w)
        centers = 0.5 * (edges[:-1] + edges[1:])
        ax.step(edges[:-1], hist, where="post", lw=1.6, color=col, label=f"BDT >= {cut:g}")
    for mass, lab in [(MASS_B0, "B0"), (MASS_BS, "Bs")]:
        ax.axvline(mass, color="black", ls="--", lw=0.9)
        ax.text(mass, ax.get_ylim()[1] * 0.95, lab, ha="center", fontsize=8)
    ax.set_yscale("log")
    ax.set_xlabel(r"$m_{\gamma\gamma}$ [GeV]")
    ax.set_ylabel("Expected Z->bb events / 0.025 GeV (before veto)")
    ax.set_title("Expected central Z->bb mass spectrum after the frozen BDT")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25, which="both")
    path = outdir / "gg_zbb_postbdt_mass_20261218.png"
    fig.savefig(path, dpi=170)
    plt.close(fig)
    summary = {}
    for cut in [0.4, 0.999, 0.9995, 0.9998, 0.9999]:
        sel = m[m.score >= cut]
        summary[str(cut)] = {"raw": int(len(sel)), "weighted_events_6e12_pre_veto": float(sel.w.sum())}
    return summary, path


def plot_isolation(review_json, outdir, max_bkg_files=40):
    review = json.loads(Path(review_json).read_text())
    paths = list(review["inputs"]["bs2gammagamma"]) + list(review["inputs"]["bd2gammagamma"])
    paths += list(review["inputs"]["zbb"])[:max_bkg_files]
    sig, bkg = [], []
    for p in paths:
        is_sig = "gammagamma" in p and "/sig_" in p
        try:
            with uproot.open(p) as f:
                if "events" not in f:
                    continue
                a = f["events"].arrays(["gg_mva_iso_g1_all_e", "gg_mva_iso_g2_all_e"], library="ak")
        except Exception:
            continue
        for field in ("gg_mva_iso_g1_all_e", "gg_mva_iso_g2_all_e"):
            v = ak.to_numpy(ak.flatten(a[field], axis=None)).astype(float)
            v = v[np.isfinite(v) & (v >= 0)]
            (sig if is_sig else bkg).append(v)
    sig = np.concatenate(sig) if sig else np.array([])
    bkg = np.concatenate(bkg) if bkg else np.array([])
    fig, ax = plt.subplots(figsize=(8.8, 4.8), layout="constrained")
    bins = np.linspace(0, 5, 51)
    if len(sig):
        ax.hist(np.clip(sig, 0, 5), bins=bins, histtype="step", lw=1.8, color="#1f4e79",
                density=True, label=f"B0/Bs signal (n={len(sig)})")
    if len(bkg):
        ax.hist(np.clip(bkg, 0, 5), bins=bins, histtype="step", lw=1.8, color="#b26a00",
                density=True, label=f"Z->bb (subset n={len(bkg)})")
    ax.set_xlabel(r"photon isolation energy in $\Delta R<0.2$ cone [GeV] (clipped at 5 GeV)")
    ax.set_ylabel("density")
    ax.set_title("Photon isolation feature used by the frozen BDT (Stage-1 subset, before BDT)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)
    path = outdir / "gg_isolation_cone_20261218.png"
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return {
        "signal_n": int(len(sig)),
        "zbb_subset_n": int(len(bkg)),
        "fraction_below_gev": {
            t: {"signal": float(np.mean(sig < t)) if len(sig) else None,
                "zbb": float(np.mean(bkg < t)) if len(bkg) else None}
            for t in (0.1, 0.2, 0.5, 1.0, 2.0)
        },
        "note": "Bounded Stage-1 subset from gg_discriminant_review_20261217; isolation is Delta R<0.2 around each photon, all particles in the same hemisphere excluding the two photons.",
    }, path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", type=Path, default=FIG)
    ap.add_argument("--skip-isolation", action="store_true")
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    reach = json.loads((DATA / "gg_sm_reach_20261212.json").read_text())
    bdt = json.loads((DATA / "gg_flavour_bdt_20261212.json").read_text())
    central = json.loads((DATA / "gg_central_window_truth_20261218/central_window_truth.json").read_text())
    links = json.loads((DATA / "gg_zbb_truth_links_tight_20261218.json").read_text())["rows"]
    cands = load_candidate_cache(reach)

    out = {"schema_version": 1, "name": "gg_postbdt_diagnostics_20261218",
           "status": "diagnostic_plots_from_frozen_outputs_not_a_new_selection"}
    out["expected"], p1 = plot_expected(reach, cands, a.outdir)
    out["efficiency_plot"] = str(plot_bdt_curves(bdt, a.outdir))
    out["truth"], p3 = plot_truth(central, links, a.outdir)
    out["mass_spectrum"], p4 = plot_mass_spectrum(reach, cands, a.outdir)
    if not a.skip_isolation:
        out["isolation"], p5 = plot_isolation(DATA / "gg_discriminant_review_20261217.json", a.outdir)
    out["figures"] = [str(p) for p in [p1, p3, p4]]
    if not a.skip_isolation:
        out["figures"].append(str(p5))
    (DATA / "gg_postbdt_diagnostics_20261218.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1)[:3000])


if __name__ == "__main__":
    main()
