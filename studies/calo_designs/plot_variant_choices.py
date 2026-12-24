#!/usr/bin/env python3
"""Figures for the configuration retention page.

Inputs are the canonical v3 table and the frozen v3 100k signal summary.
No new detector simulation or event selection is performed.
"""
import argparse
import glob
import json
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
TABLE = REPO / "config/calo_designs_v3.json"
SIGNALS = REPO / "presentations/calo_designs_v3_20261206/signal_designs_summary.json"
DEFAULT_OUT = REPO / "studies/calo_designs/figures"
OUT = REPO / "outputs/studies"
BF_REF = REPO / "config/radiative_bf_reference.json"
DEFAULT_PI0_ENERGY_JSON = REPO / "docs/data/calo_pi0_energy_spectra_20261216.json"
CENTRAL_BASE = Path("/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA")
CENTRAL_EVENT_LIMIT = 1000
R_ECAL = 2250.0  # mm, ECAL front face in the IDEA geometry used by the emulation
MPI0 = 0.1349768

Z_SOURCES = [
    ("Zbb", r"$Z\to b\bar b$", "p8_ee_Zbb_ecm91", "B_Zbb"),
    ("Zcc", r"$Z\to c\bar c$", "p8_ee_Zcc_ecm91", "B_Zcc"),
    ("Zss", r"$Z\to s\bar s$", "p8_ee_Zss_ecm91", "B_Zss"),
    ("Zud", r"$Z\to u\bar u/d\bar d$", "p8_ee_Zud_ecm91", "B_Zud"),
]
PI0_ENERGY_COLORS = {
    "Zbb": "#1f77b4",
    "Zcc": "#2ca02c",
    "Zss": "#ff7f0e",
    "Zud": "#d62728",
    "cocktail": "#222222",
    "B0->pi0pi0": "#9467bd",
    "Lb->Lambda pi0": "#8c564b",
}
PI0_ENERGY_STYLES = {
    "Zbb": "-",
    "Zcc": "-",
    "Zss": "-",
    "Zud": "-",
    "cocktail": "-",
    "B0->pi0pi0": "--",
    "Lb->Lambda pi0": ":",
}

DESIGNS = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
LABELS = {
    "idea_delphes": "IDEA ref (0.02 towers)",
    "idea_crystal": "IDEA crystal",
    "cld": "CLD Si-W",
    "allegro": "ALLEGRO LAr",
    "grainita": "GRAiNITA",
    "best": "best (benchmark)",
}
COLORS = {
    "idea_delphes": "#222222",
    "idea_crystal": "#1f77b4",
    "cld": "#d62728",
    "allegro": "#2ca02c",
    "grainita": "#9467bd",
    "best": "#777777",
}
STYLES = {
    "idea_delphes": "-",
    "idea_crystal": "-",
    "cld": "-",
    "allegro": "-",
    "grainita": "-",
    "best": "--",
}
MODES = [
    ("lb2lgamma", "Λb→Λγ"),
    ("bs2mumugamma", "Bs→μμγ"),
    ("bs2gammagamma", "Bs→γγ"),
    ("bs2kstgamma", "Bs→K*0γ"),
]


def load(path):
    return json.loads(Path(path).read_text())


def energy_resolution(d, energy):
    """Fractional energy resolution; electronics is stored in GeV."""
    s = d.get("stochastic", 0.0)
    c = d.get("constant", 0.0)
    n = d.get("electronics", 0.0)
    return np.sqrt((s * s) / energy + c * c + (n * n) / (energy * energy))


def angle_resolution(d, energy):
    """Photon angular resolution in mrad; coefficients in mrad/GeV**n."""
    a = d.get("angular_a", 0.0)
    b = d.get("angular_b", 0.0)
    c = d.get("angular_c", 0.0)
    return np.sqrt((a * a) / energy + (b * b) / (energy * energy) + c * c)


def parameter_figure(table, out):
    by_name = {d["name"]: d for d in table["designs"]}
    energy = np.geomspace(1.0, 50.0, 300)

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=150)

    ax = axes[0]
    for name in ["idea_delphes", "cld", "allegro", "grainita", "best"]:
        label = "IDEA ref / crystal" if name == "idea_delphes" else LABELS[name]
        ax.plot(energy, 100 * energy_resolution(by_name[name], energy),
                color=COLORS[name], linestyle=STYLES[name], linewidth=2.0, label=label)
    ax.set_xscale("log")
    ax.set_xlabel("Photon energy [GeV]")
    ax.set_ylabel("σ(E)/E [%]")
    ax.set_ylim(0, 16.5)
    ax.set_title("(a) Energy resolution")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1]
    # CLD and ALLEGRO use the same assumed central angular term in v3; the
    # bracket is therefore one shared band (optimistic 0.8 to pessimistic 4 mrad/sqrt(E)).
    ylo = angle_resolution(by_name["cld_ang0p8"], energy)
    yhi = angle_resolution(by_name["cld_ang4"], energy)
    ax.fill_between(energy, ylo, yhi, color="#d62728", alpha=0.12,
                    label="CLD/ALLEGRO angular bracket")
    for name in ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]:
        if name == "idea_delphes":
            # Uniform-in-tower reference: effective value quoted on the detector page.
            y = np.full_like(energy, 8.16)
            linestyle = STYLES[name]
        else:
            y = angle_resolution(by_name[name], energy)
            linestyle = ":" if name == "cld" else STYLES[name]
        ax.plot(energy, y, color=COLORS[name], linestyle=linestyle, linewidth=2.0,
                label=LABELS[name] + (" (assumed)" if name == "cld" else ""))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Photon energy [GeV]")
    ax.set_ylabel("σ(θ) [mrad]")
    ax.set_ylim(0.12, 15.0)
    ax.set_title("(b) Photon angular resolution")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper right", ncol=1, frameon=True)

    fig.suptitle("v3 emulated calorimeter response: kept setups and angular brackets", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out / "config_choices_parameters_20261216.png", bbox_inches="tight")
    plt.close(fig)


def signal_figure(summary, out):
    fig, ax = plt.subplots(figsize=(11.6, 4.8), dpi=150)
    x = np.arange(len(MODES))
    width = 0.13
    offsets = (np.arange(len(DESIGNS)) - (len(DESIGNS) - 1) / 2.0) * width
    for i, name in enumerate(DESIGNS):
        vals = []
        for mode, _ in MODES:
            vals.append(1000.0 * summary["modes"][mode]["designs"][name]["width_gev"])
        kwargs = {}
        if name == "best":
            kwargs = dict(hatch="//", alpha=0.55)
        ax.bar(x + offsets[i], vals, width=width, label=LABELS[name],
               color=COLORS[name], edgecolor="white", linewidth=0.4, **kwargs)
    ax.set_xticks(x)
    ax.set_xticklabels([label for _, label in MODES])
    ax.set_ylabel("signal mass width (IQR/1.35) [MeV]")
    ax.set_ylim(0, 190)
    ax.grid(True, axis="y", alpha=0.25)
    ax.set_title("Frozen v3 100k signal samples: mass width for the kept setups")
    ax.legend(fontsize=8, ncol=3, loc="upper left", frameon=True)
    fig.tight_layout()
    fig.savefig(out / "config_choices_signal_effect_20261216.png", bbox_inches="tight")
    plt.close(fig)


def pi0_truth(path, n=3000):
    """(E_pi0 [GeV], opening angle [rad]) for truth pi0 -> gamma gamma in a Stage-0 file."""
    br = ["Particle/Particle.PDG", "Particle/Particle.momentum.x", "Particle/Particle.momentum.y",
          "Particle/Particle.momentum.z", "Particle/Particle.daughters_begin",
          "Particle/Particle.daughters_end", "Particle#1/Particle#1.index"]
    tree = uproot.open(path)["events"].arrays(br, entry_stop=n, library="ak")
    out = []
    for ev in range(len(tree)):
        pdg = np.asarray(tree[br[0]][ev])
        px, py, pz = (np.asarray(tree[b][ev]) for b in br[1:4])
        db, de, dix = np.asarray(tree[br[4]][ev]), np.asarray(tree[br[5]][ev]), np.asarray(tree[br[6]][ev])
        for i in np.where(pdg == 111)[0]:
            ds = dix[db[i]:de[i]]
            if len(ds) != 2 or not np.all(pdg[ds] == 22):
                continue
            p1 = np.array([px[ds[0]], py[ds[0]], pz[ds[0]]])
            p2 = np.array([px[ds[1]], py[ds[1]], pz[ds[1]]])
            e1, e2 = np.linalg.norm(p1), np.linalg.norm(p2)
            out.append((e1 + e2, np.arccos(np.clip(p1 @ p2 / (e1 * e2), -1.0, 1.0))))
    return np.array(out)


def load_forced_pi0_sources():
    """Truth pi0 arrays from the two forced samples used by the separation figure."""
    bd_files = sorted(glob.glob(str(OUT / "b2gammagamma_v5_calo_100k/stage0/bd2pi0pi0/chunks/*.root")))[:2]
    lam_file = str(Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/"
                        "chunks/Lb2LambdaPi0Physics_nev1000000_chunk0_IDEA_edm4hep.root"))
    sources = [(Path(p), "B0->pi0pi0") for p in bd_files if Path(p).exists()]
    if Path(lam_file).exists():
        sources.append((Path(lam_file), "Lb->Lambda pi0"))
    out = []
    for p, kind in sources:
        out.append((p, kind, pi0_truth(p)))
    if not out:
        raise FileNotFoundError("no forced pi0 Stage-0 inputs found for the pi0 figures")
    return out


def pi0_merging_figure(table, out, forced_sources=None):
    """Truth pi0 opening angle versus the effective granularity of the kept scenarios."""
    if forced_sources is None:
        forced_sources = load_forced_pi0_sources()
    chunks = [a for _, _, a in forced_sources]
    per_source = [(kind, p.name, len(a)) for p, kind, a in forced_sources]
    arr = np.concatenate(chunks)
    E, theta = arr[:, 0], arr[:, 1]
    sel = E > 1.0

    by_name = {d["name"]: d for d in table["designs"]}
    # Distance merge and tower widths converted to the equivalent linear scale at the ECAL face.
    # Tower merging is a 2D eta-phi bin membership; the linear scale is a guide for comparison.
    scenario_thresholds = [
        (5.0, "CLD, ALLEGRO, best: 5 mm", "#d62728", "-"),
        (10.0, "IDEA crystal: 10 mm", "#1f77b4", "-"),
        (by_name["grainita"]["merge_size"] * R_ECAL, "GRAiNITA: 0.01 tower ≈ 22.5 mm", "#9467bd", "--"),
        (by_name["idea_delphes"]["merge_size"] * R_ECAL, "IDEA ref: 0.02 tower ≈ 45 mm", "#222222", "--"),
    ]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.8, 5.0), dpi=150)
    hb = a1.hexbin(E[sel], 1000 * theta[sel], gridsize=55, bins="log", cmap="Blues",
                   xscale="log", yscale="log", extent=(0.0, np.log10(60.0), 0.0, np.log10(2000.0)),
                   mincnt=1)
    cb = fig.colorbar(hb, ax=a1, pad=0.01, fraction=0.045)
    cb.set_label("truth π⁰→γγ entries per 2D bin (log colour)", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)
    Eg = np.geomspace(1.0, 60.0, 200)
    a1.plot(Eg, 1000 * 2 * MPI0 / Eg, "k:", lw=1.5, label=r"minimum opening $2m_{\pi^0}/E$")
    for size_mm, label, color, ls in scenario_thresholds:
        th_mrad = 1000 * size_mm / R_ECAL
        a1.axhline(th_mrad, color=color, lw=1.4, ls=ls, label=label)
    a1.set_xlim(1.0, 60.0)
    a1.set_ylim(1.0, 2000.0)
    a1.set_xlabel(r"$\pi^0$ energy [GeV]")
    a1.set_ylabel(r"$\gamma\gamma$ opening angle [mrad]")
    a1.set_title(r"(a) Truth $\pi^0\to\gamma\gamma$ opening angle and merge scales")
    a1.grid(True, which="both", alpha=0.2)
    a1.legend(fontsize=6.6, loc="lower left", frameon=True)
    a1.text(0.985, 0.025,
            "line = merge scale of that scenario\nabove line (larger θ): two photons resolved\nbelow line (smaller θ): merged cluster",
            transform=a1.transAxes, ha="right", va="bottom", fontsize=6.5,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.65", alpha=0.92))

    edges = np.array([2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0])
    centers = 0.5 * (edges[1:] + edges[:-1])
    a2.axhspan(0.0, 0.5, color="#e8f5e9", alpha=0.75, zorder=0)
    a2.axhspan(0.5, 1.05, color="#fff0dd", alpha=0.85, zorder=0)
    a2.axhline(0.5, color="0.35", ls=":", lw=1.0, zorder=1)
    for size_mm, label, color, ls in scenario_thresholds:
        frac = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (E >= lo) & (E < hi)
            frac.append(np.mean(theta[m] * R_ECAL < size_mm) if m.sum() > 10 else np.nan)
        frac = np.asarray(frac)
        e50 = None
        finite = np.isfinite(frac)
        if np.any(finite & (frac >= 0.5)):
            idx = int(np.argmax(finite & (frac >= 0.5)))
            if idx == 0:
                e50 = centers[0]
            else:
                x0, x1, y0, y1 = centers[idx - 1], centers[idx], frac[idx - 1], frac[idx]
                e50 = centers[idx] if not np.isfinite(y0) or y1 == y0 else x0 + (0.5 - y0) / (y1 - y0) * (x1 - x0)
        suffix = f"; 50% merged ≈ {e50:.0f} GeV" if e50 is not None else "; <50% merged to 60 GeV"
        a2.plot(centers, frac, marker="o", ms=4, lw=1.8, ls=ls, color=color, label=label + suffix)
    a2.set_xscale("log")
    a2.set_xlim(2.0, 60.0)
    a2.set_ylim(0.0, 1.05)
    a2.set_xlabel(r"$\pi^0$ energy [GeV]  (higher energy → more merging)")
    a2.set_ylabel(r"fraction of $\pi^0$ merged into one cluster")
    a2.set_title(r"(b) Fraction seen as one cluster (merged)")
    a2.grid(True, which="both", alpha=0.2)
    a2.text(2.15, 0.97, "most π⁰ merged\n(one cluster; unresolved)", fontsize=7.2,
            color="#8a3b12", va="top", zorder=5)
    a2.text(2.15, 0.04, "most π⁰ resolved\n(two separate clusters)", fontsize=7.2,
            color="#1b5e20", va="bottom", zorder=5)
    a2.legend(fontsize=6.4, loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=2, frameon=False)

    sample_txt = "; ".join(f"{kind}: {n:,}" for kind, _, n in per_source)
    subtitle = (f"Truth π⁰→γγ from forced Stage-0 samples ({sample_txt}; first 3k events per chunk); "
                f"N = {int(sel.sum()):,} pairs with Eπ0 > 1 GeV; no detector response applied")
    fig.suptitle(r"Kept v3 scenarios: $\pi^0\to\gamma\gamma$ separation vs granularity (truth guide)",
                 fontsize=12, y=0.99)
    fig.text(0.5, 0.945, subtitle, ha="center", va="top", fontsize=7.4, color="#333")
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(out / "config_choices_pi0_merging_20261216.png", bbox_inches="tight")
    plt.close(fig)


def _weighted_quantile(values, weights, q=0.5):
    order = np.argsort(values)
    v, w = values[order], weights[order]
    c = np.cumsum(w) / np.sum(w)
    return float(v[min(np.searchsorted(c, q), len(v) - 1)])


def _hist_density(energy, weights, edges):
    h, _ = np.histogram(energy, bins=edges, weights=weights, density=True)
    return h


def pi0_energy_spectrum_figure(out, forced_sources, json_out):
    """Truth pi0 energy spectra for central Z->qq samples and forced B decays."""
    bf = load(BF_REF)
    edges = np.linspace(0.0, 46.0, 47)
    centers = 0.5 * (edges[1:] + edges[:-1])
    datasets = []
    cocktail_E, cocktail_w, cocktail_files = [], [], []

    for key, plot_label, dirname, bf_key in Z_SOURCES:
        files = sorted(glob.glob(str(CENTRAL_BASE / dirname / "events_*.root")))
        if not files:
            raise FileNotFoundError(f"no central Z sample files for {dirname}")
        path = Path(files[0])
        arr = pi0_truth(path, n=CENTRAL_EVENT_LIMIT)
        E = arr[:, 0]
        E = E[E > 0]
        datasets.append({
            "key": key,
            "label": key,
            "plot_label": plot_label,
            "kind": "central Z->qq",
            "events": CENTRAL_EVENT_LIMIT,
            "files": [str(path)],
            "bf_key": bf_key,
            "E": E,
            "w": np.ones_like(E),
        })
        w = np.full(len(E), float(bf[bf_key]))
        cocktail_E.append(E)
        cocktail_w.append(w)
        cocktail_files.append(str(path))

    # Group the two B0 -> pi0 pi0 chunks into one curve; Lambda_b stays one curve.
    grouped = {}
    for p, kind, arr in forced_sources:
        g = grouped.setdefault(kind, {"files": [], "E": [], "events": 0})
        E = arr[:, 0]
        g["E"].append(E[E > 0])
        g["files"].append(str(p))
        g["events"] += 3000
    forced_labels = {
        "B0->pi0pi0": (r"$B^0\to\pi^0\pi^0$ (forced)", "B0->pi0pi0"),
        "Lb->Lambda pi0": (r"$\Lambda_b\to\Lambda\pi^0$ (forced)", "Lb->Lambda pi0"),
    }
    for kind, g in grouped.items():
        plot_label, plain_label = forced_labels.get(kind, (kind, kind))
        E = np.concatenate(g["E"])
        datasets.append({
            "key": plain_label,
            "label": plain_label,
            "plot_label": plot_label,
            "kind": "forced B decay",
            "events": g["events"],
            "files": g["files"],
            "bf_key": None,
            "E": E,
            "w": np.ones_like(E),
        })

    cocktail_E = np.concatenate(cocktail_E)
    cocktail_w = np.concatenate(cocktail_w)
    datasets.append({
        "key": "cocktail",
        "label": "Z->qq cocktail (BF-weighted)",
        "plot_label": r"$Z\to q\bar q$ cocktail (BF-weighted)",
        "kind": "cocktail",
        "events": CENTRAL_EVENT_LIMIT * len(Z_SOURCES),
        "files": cocktail_files,
        "bf_key": None,
        "E": cocktail_E,
        "w": cocktail_w,
    })

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.8, 5.1), dpi=150)
    xgrid = np.linspace(0.0, 45.0, 181)
    histograms = {}
    sample_summary = []

    for ds in datasets:
        E, w = ds["E"], ds["w"]
        key = ds["key"]
        color = PI0_ENERGY_COLORS.get(key, "#555555")
        ls = PI0_ENERGY_STYLES.get(key, "-")
        lw = 2.4 if key == "cocktail" else 1.7
        h = _hist_density(E, w, edges)
        histograms[key] = [round(float(x), 8) for x in h]
        y = np.where(h > 0, h, np.nan)
        a1.step(centers, y, where="mid", color=color, ls=ls, lw=lw, label=ds["plot_label"])
        tail = np.array([w[E > x].sum() for x in xgrid], dtype=float) / np.sum(w)
        a2.plot(xgrid, tail, color=color, ls=ls, lw=lw, label=ds["plot_label"])
        sample_summary.append({
            "key": key,
            "label": ds["label"],
            "kind": ds["kind"],
            "events": ds["events"],
            "files": ds["files"],
            "bf_key": ds["bf_key"],
            "n_pi0": int(len(E)),
            "median_E_GeV": round(_weighted_quantile(E, w), 4),
            "fraction_gt_16GeV": round(float(w[E > 16.0].sum() / w.sum()), 5),
            "fraction_gt_33GeV": round(float(w[E > 33.0].sum() / w.sum()), 5),
        })

    for ax in (a1, a2):
        for x in (16.0, 33.0):
            ax.axvline(x, color="0.45", ls=":", lw=1.1, zorder=1)
        ax.set_xlim(0.0, 45.0)
        ax.grid(True, which="both", alpha=0.2)
    a1.set_yscale("log")
    a1.set_ylim(5e-5, None)
    a1.set_xlabel(r"$\pi^0$ energy [GeV]")
    a1.set_ylabel(r"normalized $\pi^0$ density [GeV$^{-1}$]")
    a1.set_title(r"(a) Truth $\pi^0$ energy spectra")
    a1.legend(fontsize=6.4, loc="upper right", frameon=True)
    a1.text(0.985, 0.03,
            "dotted lines: majority-merged E50 from the separation figure\n"
            "reference ≈16 GeV; GRAiNITA ≈33 GeV",
            transform=a1.transAxes, ha="right", va="bottom", fontsize=6.4,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.65", alpha=0.92))

    a2.set_ylim(0.0, 1.02)
    a2.set_xlabel(r"$\pi^0$ energy threshold $E_{\rm cut}$ [GeV]")
    a2.set_ylabel(r"fraction of $\pi^0$ with $E > E_{\rm cut}$")
    a2.set_title(r"(b) High-energy tail above a threshold")
    a2.text(0.985, 0.97,
            "vertical dotted lines: E50(ref)≈16 GeV; E50(GRAiNITA)≈33 GeV\n"
            "5 mm / 10 mm designs: <50% merged up to 60 GeV (off scale)",
            transform=a2.transAxes, ha="right", va="top", fontsize=6.4,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.65", alpha=0.92))

    subtitle = (f"Truth π⁰ energy from central Z→qq Stage-0 samples (first {CENTRAL_EVENT_LIMIT:,} events per "
                f"flavour) and forced B-decay samples (same as the separation figure); no detector response")
    fig.suptitle(r"Typical truth $\pi^0$ energy spectra in the analysis input samples", fontsize=12, y=0.99)
    fig.text(0.5, 0.945, subtitle, ha="center", va="top", fontsize=7.2, color="#333")
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(out / "config_choices_pi0_energy_spectrum_20261216.png", bbox_inches="tight")
    plt.close(fig)

    payload = {
        "date": "2026-12-16",
        "provenance": {
            "central_base": str(CENTRAL_BASE),
            "central_event_limit_per_flavour": CENTRAL_EVENT_LIMIT,
            "bf_reference": str(BF_REF),
            "forced_sources": str(OUT / "b2gammagamma_v5_calo_100k/stage0/bd2pi0pi0/chunks/*.root")
            + "; /eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks/Lb2LambdaPi0Physics_nev1000000_chunk0_IDEA_edm4hep.root",
            "detector_response": "none (truth-level pi0->gamma gamma)",
            "cocktail_weights": "BF(Z->qq) per pi0 row; normalized after summing flavours",
        },
        "sample_summary": sample_summary,
        "histograms": {
            "edges_GeV": [round(float(x), 4) for x in edges],
            "centers_GeV": [round(float(x), 4) for x in centers],
            "density_per_GeV": histograms,
        },
    }
    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(payload, indent=2) + "\n")


def truth_neutral_merging(path, pdgs=(111, 221), n=3000):
    """Truth (E, tower02, tower01, dist5, dist10) for pi0/eta -> gamma gamma."""
    br = ["Particle/Particle.PDG", "Particle/Particle.momentum.x", "Particle/Particle.momentum.y",
          "Particle/Particle.momentum.z", "Particle/Particle.daughters_begin",
          "Particle/Particle.daughters_end", "Particle#1/Particle#1.index"]
    tree = uproot.open(path)["events"].arrays(br, entry_stop=n, library="ak")
    out = {int(p): [] for p in pdgs}
    for ev in range(len(tree)):
        pdg = np.asarray(tree[br[0]][ev])
        px, py, pz = (np.asarray(tree[b][ev]) for b in br[1:4])
        db, de, dix = (np.asarray(tree[b][ev]) for b in br[4:7])
        for pid in pdgs:
            for i in np.where(pdg == pid)[0]:
                ds = dix[db[i]:de[i]]
                if len(ds) != 2 or not np.all(pdg[ds] == 22):
                    continue
                p1 = np.array([px[ds[0]], py[ds[0]], pz[ds[0]]])
                p2 = np.array([px[ds[1]], py[ds[1]], pz[ds[1]]])
                e1, e2 = np.linalg.norm(p1), np.linalg.norm(p2)
                if e1 <= 0 or e2 <= 0:
                    continue
                theta = np.arccos(np.clip(p1 @ p2 / (e1 * e2), -1.0, 1.0))
                eta, phi = [], []
                for p in (p1, p2):
                    pt = np.hypot(p[0], p[1])
                    eta.append(np.arcsinh(p[2] / pt))
                    phi.append(np.arctan2(p[1], p[0]))
                tower02 = (np.floor(eta[0] / 0.02) == np.floor(eta[1] / 0.02)
                           and np.floor(phi[0] / 0.02) == np.floor(phi[1] / 0.02))
                tower01 = (np.floor(eta[0] / 0.01) == np.floor(eta[1] / 0.01)
                           and np.floor(phi[0] / 0.01) == np.floor(phi[1] / 0.01))
                dist5 = theta * R_ECAL < 5.0
                dist10 = theta * R_ECAL < 10.0
                out[int(pid)].append((e1 + e2, tower02, tower01, dist5, dist10))
    return {pid: np.asarray(v, dtype=float) for pid, v in out.items()}


def _wilson_interval(k, n, z=1.0):
    if n <= 0:
        return np.nan, np.nan, np.nan
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    return p, max(0.0, center - half), min(1.0, center + half)


def _bin_merge_stats(energy, flag, edges):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (energy >= lo) & (energy < hi)
        n = int(m.sum())
        k = int(flag[m].sum()) if n else 0
        p, loh, hih = _wilson_interval(k, n)
        rows.append({"lo_GeV": float(lo), "hi_GeV": float(hi),
                     "center_GeV": float(np.sqrt(lo * hi)),
                     "n": n, "k": k, "fraction": None if n == 0 else float(p),
                     "err_low": None if n == 0 else float(p - loh),
                     "err_high": None if n == 0 else float(hih - p)})
    return rows


def _merge_proxy_by_mode(mode_energy, forced_energy, forced_flag, edges):
    idx = np.searchsorted(edges, mode_energy, side="right") - 1
    valid = (idx >= 0) & (idx < len(edges) - 1)
    p_bins = np.full(len(edges) - 1, np.nan)
    for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        m = (forced_energy >= lo) & (forced_energy < hi)
        if m.sum() >= 20:
            p_bins[j] = forced_flag[m].mean()
    vals = p_bins[idx[valid]]
    vals = vals[np.isfinite(vals)]
    return float(vals.mean()) if len(vals) else None, int(valid.sum())


def zbb_neutral_merging_figure(out, forced_sources, json_out):
    """Z->bb pi0/eta truth environment + conditional merging curves + mode proxy."""
    zbb_files = sorted(glob.glob(str(CENTRAL_BASE / "p8_ee_Zbb_ecm91/events_*.root")))
    if not zbb_files:
        raise FileNotFoundError("no central Z->bb sample files found")
    zbb_path = Path(zbb_files[0])
    zbb = truth_neutral_merging(zbb_path, pdgs=(111, 221), n=CENTRAL_EVENT_LIMIT)

    forced_pi0_parts = []
    for p, _, _ in forced_sources:
        forced_pi0_parts.append(truth_neutral_merging(p, pdgs=(111,), n=3000)[111])
    forced_pi0 = np.concatenate(forced_pi0_parts) if forced_pi0_parts else np.empty((0, 5))
    eta_path = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/"
                    "chunks/Lb2LambdaEtaPhysics_nev1000000_chunk0_IDEA_edm4hep.root")
    if not eta_path.exists():
        raise FileNotFoundError(str(eta_path))
    forced_eta = truth_neutral_merging(eta_path, pdgs=(221,), n=3000)[221]

    edges = np.array([2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0])
    design_specs = [
        ("idea_delphes", "IDEA ref: 0.02 tower", "tower02", "#222222", "o"),
        ("grainita", "GRAiNITA: 0.01 tower", "tower01", "#9467bd", "s"),
        ("idea_crystal", "IDEA crystal: 10 mm", "dist10", "#1f77b4", "^"),
        ("fine5", "CLD/ALLEGRO/best: 5 mm", "dist5", "#d62728", "v"),
    ]
    col_idx = {"tower02": 1, "tower01": 2, "dist5": 3, "dist10": 4}

    def _summary(arr, e_min=2.0):
        base = arr[arr[:, 0] > 0] if len(arr) else arr
        sel = arr[arr[:, 0] >= e_min] if len(arr) else arr
        out_d = {
            "n_all": int(len(base)),
            "n_above_2GeV": int(len(sel)),
            "median_E_GeV": float(np.median(sel[:, 0])) if len(sel) else None,
            "max_E_GeV": float(np.max(sel[:, 0])) if len(sel) else None,
            "merged_above_2GeV": {},
        }
        for key, _, flag, _, _ in design_specs:
            k = int(sel[:, col_idx[flag]].sum()) if len(sel) else 0
            n = int(len(sel))
            out_d["merged_above_2GeV"][key] = {
                "k": k, "n": n, "fraction": (k / n) if n else None,
                "wilson_low": _wilson_interval(k, n)[1] if n else None,
                "wilson_high": _wilson_interval(k, n)[2] if n else None,
            }
        return out_d

    zbb_pi0 = _summary(zbb[111], 2.0)
    zbb_eta = _summary(zbb[221], 2.0)
    curves_pi0 = {key: _bin_merge_stats(forced_pi0[:, 0][forced_pi0[:, 0] >= 2.0],
                                        forced_pi0[:, col_idx[flag]][forced_pi0[:, 0] >= 2.0], edges)
                  for key, _, flag, _, _ in design_specs}
    curves_eta = {key: _bin_merge_stats(forced_eta[:, 0][forced_eta[:, 0] >= 2.0],
                                        forced_eta[:, col_idx[flag]][forced_eta[:, 0] >= 2.0], edges)
                  for key, _, flag, _, _ in design_specs}

    # Frozen v3 signal photon candidates: first 10 Stage-1 files per mode.
    mode_sources = [
        ("Lambda_b->Lambda gamma", r"$\Lambda_b\to\Lambda\gamma$",
         "lbgamma_v5_calo_v3_100k/stage1/signal_physics", "lb", ["lb_photon_energy"]),
        ("B0->K*0 gamma", r"$B^0\to K^{*0}\gamma$",
         "sig_v5_calo_v3_kst/stage1/bd2kstgamma", "bk", ["bk_photon_energy"]),
        ("Bs->mumu gamma", r"$B_s\to\mu\mu\gamma$",
         "sig_v5_calo_v3_mumu/stage1/bs2mumugamma", "bs", ["bs_photon_energy"]),
        ("Bs->gamma gamma", r"$B_s\to\gamma\gamma$",
         "sig_v5_calo_v3_gg/stage1/bs2gammagamma", "gg", ["gg_photon1_energy", "gg_photon2_energy"]),
    ]
    modes = []
    strip_colors = ["#4c78a8", "#f58518", "#54a24b", "#e45756"]
    for (name, plot_label, rel, prefix, cols), color in zip(mode_sources, strip_colors):
        files = sorted(glob.glob(str((OUT / rel).resolve() / "*.root")))[:10]
        if not files:
            raise FileNotFoundError(f"no Stage-1 files for {rel}")
        energies = []
        for f in files:
            a = uproot.open(f)["events"].arrays(cols + [f"{prefix}_truth_matched"])
            tm = a[f"{prefix}_truth_matched"] == 1
            for c in cols:
                energies.append(ak.to_numpy(ak.flatten(a[c][tm])))
        e = np.concatenate(energies) if energies else np.array([])
        e = e[e > 0]
        if len(e) == 0:
            raise RuntimeError(f"no truth-matched photons in {rel}")
        q = np.percentile(e, [10, 50, 90])
        proxies_pi0, proxies_eta = {}, {}
        for key, _, flag, _, _ in design_specs:
            p_pi0, _ = _merge_proxy_by_mode(e, forced_pi0[:, 0], forced_pi0[:, col_idx[flag]], edges)
            p_eta, _ = _merge_proxy_by_mode(e, forced_eta[:, 0], forced_eta[:, col_idx[flag]], edges)
            proxies_pi0[key] = p_pi0
            proxies_eta[key] = p_eta
        modes.append({
            "name": name, "plot_label": plot_label, "color": color,
            "files": files, "n_files": len(files), "n_photons": int(len(e)),
            "q10_GeV": float(q[0]), "median_GeV": float(q[1]), "q90_GeV": float(q[2]),
            "proxy_pi0_merged": proxies_pi0, "proxy_eta_merged": proxies_eta,
        })

    fig = plt.figure(figsize=(13.2, 6.9), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 3.0], hspace=0.07, wspace=0.18)
    a0 = fig.add_subplot(gs[0, :])
    a1 = fig.add_subplot(gs[1, 0])
    a2 = fig.add_subplot(gs[1, 1])

    for y, m in enumerate(modes):
        a0.barh(y, m["q90_GeV"] - m["q10_GeV"], left=m["q10_GeV"], height=0.48,
                color=m["color"], alpha=0.82)
        a0.plot([m["median_GeV"], m["median_GeV"]], [y - 0.26, y + 0.26], color="black", lw=2.0)
        a0.text(m["q90_GeV"] * 1.06, y, f"{m['median_GeV']:.1f} GeV", va="center", fontsize=7.0)
    a0.set_yticks(range(len(modes)), [m["plot_label"] for m in modes])
    a0.invert_yaxis()
    a0.set_xscale("log")
    a0.set_xlim(2.0, 60.0)
    a0.set_ylim(len(modes) - 0.5, -0.5)
    a0.tick_params(axis="x", labelbottom=False)
    a0.grid(True, which="both", axis="x", alpha=0.2)
    a0.set_title(r"(a) Signal-photon energy proxy: frozen v3 modes (truth-matched Stage-1; bar 10--90%, tick median)",
                 fontsize=9.5)

    for ax, curves, title in [
        (a1, curves_pi0, r"(b) $\pi^0\to\gamma\gamma$: conditional merged fraction"),
        (a2, curves_eta, r"(c) $\eta\to\gamma\gamma$: conditional merged fraction"),
    ]:
        ax.set_xscale("log")
        ax.set_xlim(2.0, 60.0)
        ax.set_ylim(0.0, 0.33)
        ax.grid(True, which="both", alpha=0.2)
        ax.set_xlabel("Neutral energy [GeV]")
        ax.set_title(title, fontsize=9.5)
        for key, label, flag, color, marker in design_specs:
            rows = [r for r in curves[key] if r["n"] >= 20 and r["fraction"] is not None]
            x = [r["center_GeV"] for r in rows]
            y = [r["fraction"] for r in rows]
            ylo = [r["err_low"] for r in rows]
            yhi = [r["err_high"] for r in rows]
            ax.errorbar(x, y, yerr=[ylo, yhi], color=color, marker=marker, ms=4.2,
                        lw=1.5, capsize=2.5, label=label)
    a1.set_ylabel("fraction merged into one cluster")
    a1.legend(fontsize=6.7, loc="upper left", frameon=True)
    a1.text(0.985, 0.03,
            f"Z→bb first 1,000 events:\n"
            f"{zbb_pi0['merged_above_2GeV']['idea_delphes']['k']} / "
            f"{zbb_pi0['n_above_2GeV']:,} π⁰ above 2 GeV merged\n"
            f"in ref 0.02 tower ({100*zbb_pi0['merged_above_2GeV']['idea_delphes']['fraction']:.2f}%); "
            f"0 in 0.01 tower / 10 mm / 5 mm",
            transform=a1.transAxes, ha="right", va="bottom", fontsize=6.6,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.65", alpha=0.92))
    a2.axvline(2.0 * 0.547862 / 0.02, color="0.4", ls=":", lw=1.1)
    a2.text(2.0 * 0.547862 / 0.02 * 0.94, 0.97,
            "2mη / 0.02 ≈ 55 GeV\n(0.02-tower kinematic scale)", ha="right", va="top",
            rotation=90, fontsize=6.4, color="0.35", transform=a2.get_xaxis_transform())
    a2.text(0.985, 0.03,
            f"Z→bb: {zbb_eta['merged_above_2GeV']['idea_delphes']['k']} / "
            f"{zbb_eta['n_above_2GeV']:,} η above 2 GeV merged\n"
            f"forced Λb→Λη: {int(forced_eta[:, col_idx['tower02']][forced_eta[:,0]>=2].sum())} / "
            f"{int((forced_eta[:,0]>=2).sum()):,} η merged (E ≤ {forced_eta[:,0].max():.0f} GeV)",
            transform=a2.transAxes, ha="right", va="bottom", fontsize=6.6,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.65", alpha=0.92))

    subtitle = ("Truth π⁰/η→γγ kinematics from high-stat forced Stage-0 samples (exact v3 merge rules: "
                "2D η–φ towers for 0.02/0.01; 5/10 mm distance at ECAL); Z→bb from first 1,000 central "
                "events; mode proxy averages over v3 signal-photon energies. No detector response; "
                "E_neutral = E_γ is a proxy, not a background rate.")
    fig.suptitle(r"Granularity and merged $\pi^0/\eta$: signal-photon energy proxy in Z$\to b\bar b$",
                 fontsize=12, y=0.987)
    fig.text(0.5, 0.946, subtitle, ha="center", va="top", fontsize=7.0, color="#333")
    fig.subplots_adjust(left=0.105, right=0.985, top=0.84, bottom=0.10, hspace=0.32, wspace=0.18)
    fig.savefig(out / "config_choices_zbb_neutral_merging_modes_20261216.png", bbox_inches="tight")
    plt.close(fig)

    payload = {
        "date": "2026-12-16",
        "provenance": {
            "zbb_file": str(zbb_path),
            "zbb_events_read": CENTRAL_EVENT_LIMIT,
            "forced_pi0_files": [str(p) for p, _, _ in forced_sources],
            "forced_eta_file": str(eta_path),
            "forced_events_per_chunk": 3000,
            "merge_rules": "v3: idea_delphes tower 0.02; grainita tower 0.01; crystal distance 10 mm; "
                           "cld/allegro/best distance 5 mm; truth photon directions at ECAL face",
            "mode_photon_proxy": "frozen v3 Stage-1 truth-matched photons, first 10 files per mode; "
                                 "conditional merged probability averaged over mode photon energy distribution",
            "caveat": "Proxy only: evaluating pi0/eta merged probability at E_neutral=E_gamma is not a "
                      "background probability or rate; no detector response or shower-shape modelling.",
        },
        "zbb_summary": {"pi0": zbb_pi0, "eta": zbb_eta},
        "forced_conditional_curves": {
            "bins": {"edges_GeV": edges.tolist()},
            "pi0": curves_pi0,
            "eta": curves_eta,
        },
        "mode_photon_proxy": modes,
    }
    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(payload, indent=2) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", type=Path, default=TABLE)
    ap.add_argument("--signals", type=Path, default=SIGNALS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--json-out", type=Path, default=DEFAULT_PI0_ENERGY_JSON)
    ap.add_argument("--merging-json-out", type=Path,
                    default=REPO / "docs/data/calo_zbb_neutral_merging_20261216.json")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    table = load(args.table)
    forced_sources = load_forced_pi0_sources()
    parameter_figure(table, args.out_dir)
    signal_figure(load(args.signals), args.out_dir)
    pi0_merging_figure(table, args.out_dir, forced_sources)
    pi0_energy_spectrum_figure(args.out_dir, forced_sources, args.json_out)
    zbb_neutral_merging_figure(args.out_dir, forced_sources, args.merging_json_out)
    print(f"wrote {args.out_dir / 'config_choices_parameters_20261216.png'}")
    print(f"wrote {args.out_dir / 'config_choices_signal_effect_20261216.png'}")
    print(f"wrote {args.out_dir / 'config_choices_pi0_merging_20261216.png'}")
    print(f"wrote {args.out_dir / 'config_choices_pi0_energy_spectrum_20261216.png'}")
    print(f"wrote {args.out_dir / 'config_choices_zbb_neutral_merging_modes_20261216.png'}")
    print(f"wrote {args.json_out}")
    print(f"wrote {args.merging_json_out}")


if __name__ == "__main__":
    main()
