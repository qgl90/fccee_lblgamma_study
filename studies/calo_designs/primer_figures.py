#!/usr/bin/env python3
"""Explanatory figures for the calorimetry primer page.

primer_energy_resolution.png  sigma(E)/E vs E for every design (config/calo_designs_v1.json), with the
                              10-90% photon-energy range of each channel's truth-matched signal photons.
primer_pi0_merging.png        pi0 opening angle vs pi0 energy (truth, forced Lambda pi0 and B0 -> pi0 pi0
                              samples) against the angle a cell of size d subtends at the ECAL
                              (d / 2250 mm); the merged fraction vs pi0 energy per cell size.
primer_mass_budget.png        signal mass width per design with only the energy term, only the direction
                              term, and both (config/studies/calo_budget_*.yaml), if those outputs exist.
"""
import argparse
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

OUT = REPO / "outputs/studies"
R_ECAL = 2250.  # mm, barrel front face in the Delphes IDEA card geometry used by calo_emulation.h
MPI0 = 0.1349768
DES = [d for d in json.loads((REPO / "config/calo_designs_v1.json").read_text())["designs"] if not d["name"].startswith("scan_")]
LAB = {"idea_delphes": "IDEA (Delphes towers)", "idea_crystal": "IDEA crystal", "cld": "CLD Si-W", "allegro": "ALLEGRO LAr",
       "grainita": "GRAiNITA", "best": "best case"}
COL = {"idea_delphes": "#555555", "idea_crystal": "#1f5fa8", "cld": "#e6a23c", "allegro": "#3a9d5d", "grainita": "#8e44ad", "best": "#c0392b"}
MODES = [("Λb→Λγ", "lbgamma_v5_calo_100k", "signal_physics", "lb", ["lb_photon_energy"]),
         ("B0→K*0γ", "bkstgamma_v5_calo_100k", "bd2kstgamma", "bk", ["bk_photon_energy"]),
         ("Bs→μμγ", "bmumugamma_v5_calo_100k", "bs2mumugamma", "bs", ["bs_photon_energy"]),
         ("Bs→γγ", "b2gammagamma_v5_calo_100k", "bs2gammagamma", "gg", ["gg_photon1_energy", "gg_photon2_energy"])]


def photon_energies(study, sample, prefix, cols, max_files=10):
    files = sorted(glob.glob(str(OUT / study / "stage1" / sample / "*.root")))[:max_files]
    if not files and study.endswith("_100k"):
        files = sorted(glob.glob(str(OUT / study.replace("_100k", "_pilot") / "stage1" / sample / "*.root")))
    e = []
    for f in files:
        a = uproot.open(f)["events"].arrays(cols + [f"{prefix}_truth_matched"])
        tm = a[f"{prefix}_truth_matched"] == 1
        for c in cols:
            e.append(ak.to_numpy(ak.flatten(a[c][tm])))
    e = np.concatenate(e) if e else np.array([])
    return e[e > 0]


def fig_energy(out):
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 7.2), gridspec_kw={"height_ratios": [2.3, 1]}, sharex=True)
    E = np.geomspace(0.5, 60, 400)
    for d in DES:
        s, c, n = d["stochastic"], d["constant"], d["electronics"]
        a1.plot(E, 100 * np.sqrt(s * s / E + c * c + (n / E) ** 2), color=COL[d["name"]], lw=2.2 if d["name"] in ("idea_delphes", "best") else 1.6,
                label=f"{LAB[d['name']]}: {100 * s:.1f}%/$\\sqrt{{E}}$ $\\oplus$ {100 * c:.1f}% $\\oplus$ {1000 * n:.0f} MeV/E")
    a1.axvline(2.0, color="0.4", ls=":", lw=1.2); a1.text(2.1, 9.5, "2 GeV photon\nthreshold", fontsize=9, color="0.3")
    a1.set(xscale="log", ylabel=r"photon energy resolution $\sigma_E/E$ [%]"); a1.set_ylim(0, 16)
    a1.legend(fontsize=8.5, loc="upper right", bbox_to_anchor=(1, 0.86)); ts.label(a1, sub="resolution assumed for each design (stochastic, constant, noise terms)")
    rows = []
    for i, (lab, st, sm, pre, cols) in enumerate(MODES):
        e = photon_energies(st, sm, pre, cols)
        if len(e) < 20:
            continue
        q = np.percentile(e, [10, 50, 90])
        a2.plot([q[0], q[2]], [i, i], lw=8, color="#9bb7d4", solid_capstyle="butt"); a2.plot([q[1]], [i], "|", ms=16, mew=2.5, color="black")
        rows.append((lab, q.tolist(), int(len(e))))
    a2.set_yticks(range(len(MODES)), [m[0] for m in MODES]); a2.invert_yaxis()
    a2.set_xlabel(r"photon energy $E_\gamma$ [GeV] (bar: 10-90% of truth-matched signal photons, tick: median)")
    a2.set_xlim(0.5, 60)
    fig.tight_layout(); ts.save(fig, "primer_energy_resolution.png", out)
    return rows


def pi0_truth(path, n=3000):
    """(E_pi0, opening angle) for pi0 -> gamma gamma in a Stage-0 EDM4hep file."""
    br = ["Particle/Particle.PDG", "Particle/Particle.momentum.x", "Particle/Particle.momentum.y", "Particle/Particle.momentum.z",
          "Particle/Particle.daughters_begin", "Particle/Particle.daughters_end", "Particle#1/Particle#1.index"]
    a = uproot.open(path)["events"].arrays(br, entry_stop=n, library="ak")
    out = []
    for ev in range(len(a)):
        pdg = np.asarray(a[br[0]][ev]); px, py, pz = (np.asarray(a[b][ev]) for b in br[1:4])
        db, de, dix = np.asarray(a[br[4]][ev]), np.asarray(a[br[5]][ev]), np.asarray(a[br[6]][ev])
        for i in np.where(pdg == 111)[0]:
            ds = dix[db[i]:de[i]]
            if len(ds) != 2 or not np.all(pdg[ds] == 22):
                continue
            p1 = np.array([px[ds[0]], py[ds[0]], pz[ds[0]]]); p2 = np.array([px[ds[1]], py[ds[1]], pz[ds[1]]])
            e1, e2 = np.linalg.norm(p1), np.linalg.norm(p2)
            out.append((e1 + e2, np.arccos(np.clip(p1 @ p2 / (e1 * e2), -1, 1))))
    return np.array(out)


def fig_merging(out):
    srcs = sorted(glob.glob(str(OUT / "b2gammagamma_v5_calo_100k/stage0/bd2pi0pi0/chunks/*.root")))[:2] or \
        sorted(glob.glob(str(OUT / "b2gammagamma_v5_calo_pilot/stage0/bd2pi0pi0/chunks/*.root")))
    srcs += [str(Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks/"
                      "Lb2LambdaPi0Physics_nev1000000_chunk0_IDEA_edm4hep.root"))]
    arr = np.concatenate([pi0_truth(p) for p in srcs if Path(p).exists()])
    E, th = arr[:, 0], arr[:, 1]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 5.0))
    sel = E > 1
    a1.hexbin(E[sel], 1000 * th[sel], gridsize=60, bins="log", cmap="Blues", xscale="log", yscale="log", extent=(0, np.log10(60), 0, np.log10(2000)))
    Eg = np.geomspace(1, 60, 200)
    a1.plot(Eg, 1000 * 2 * MPI0 / Eg, "k--", lw=1.6, label=r"minimum opening $2m_{\pi^0}/E$")
    for d_mm, c in ((5, COL["best"]), (10, COL["idea_crystal"]), (20, "#8e44ad"), (45, COL["idea_delphes"])):
        th_c = 1000 * d_mm / R_ECAL
        a1.axhline(th_c, color=c, lw=1.6)
        e_m = 2 * MPI0 / (d_mm / R_ECAL)
        a1.text(1.1, th_c * 1.08, f"{d_mm} mm cell: {th_c:.1f} mrad" + (f", merges above ~{e_m:.0f} GeV" if e_m < 60 else ", no merging below 60 GeV"), fontsize=8.5, color=c)
    a1.set(xlabel=r"$\pi^0$ energy [GeV]", ylabel=r"$\gamma\gamma$ opening angle [mrad]")
    a1.legend(loc="center right", fontsize=9, bbox_to_anchor=(0.99, 0.66)); ts.label(a1, sub=r"truth $\pi^0\to\gamma\gamma$ (forced $\Lambda\pi^0$, $B^0\to\pi^0\pi^0$)", loc="right")
    edges = np.array([2, 5, 10, 15, 20, 25, 30, 40, 50])
    c_ = 0.5 * (edges[1:] + edges[:-1])
    for d_mm, c in ((5, COL["best"]), (10, COL["idea_crystal"]), (20, "#8e44ad"), (45, COL["idea_delphes"])):
        fr = [np.mean(th[(E >= lo) & (E < hi)] * R_ECAL < d_mm) if np.sum((E >= lo) & (E < hi)) > 10 else np.nan
              for lo, hi in zip(edges[:-1], edges[1:])]
        a2.plot(c_, fr, "o-", ms=5, color=c, label=f"photons closer than {d_mm} mm")
    a2.set(xlabel=r"$\pi^0$ energy [GeV]", ylabel=r"fraction of $\pi^0$ seen as one cluster"); a2.set_ylim(0, 1.05)
    a2.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 0.86)); ts.label(a2, sub="separation at the ECAL front face ≈ opening angle × 2.25 m")
    fig.tight_layout(); ts.save(fig, "primer_pi0_merging.png", out)
    return {"pi0": int(len(E)), "files": srcs}


def fig_budget(out):
    sets = [("Λb→Λγ", "calo_budget_lb", "signal_physics", "lb"), ("Bs→μμγ", "calo_budget_mumu", "bs2mumugamma", "bs"),
            ("Bs→γγ", "calo_budget_gg", "bs2gammagamma", "gg")]
    names = [d["name"] for d in DES]
    res = {}
    for lab, st, sm, pre in sets:
        files = sorted(glob.glob(str(OUT / st / "stage1" / sm / "*.root")))
        if not files:
            continue
        cols = [f"{pre}_truth_matched"] + [f"{pre}_mass_calo_{n}{suf}" for n in names for suf in ("", "_E", "_A")]
        a = ak.concatenate([uproot.open(f)["events"].arrays(cols) for f in files])
        tm = a[f"{pre}_truth_matched"] == 1
        w = {}
        for n in names:
            for suf in ("", "_E", "_A"):
                m = ak.to_numpy(ak.flatten(a[f"{pre}_mass_calo_{n}{suf}"][tm])); m = m[(m > 4.5) & (m < 6.5)]
                w[n + suf] = 1000 * np.subtract(*np.percentile(m, [75, 25])) / 1.35 if len(m) > 50 else np.nan
        res[lab] = {"widths_mev": w, "candidates": int(ak.sum(tm))}
    if not res:
        return None
    fig, axs = plt.subplots(1, len(res), figsize=(5.0 * len(res), 4.9), squeeze=False)
    for ax, (lab, r) in zip(axs[0], res.items()):
        w = r["widths_mev"]; x = np.arange(len(names))
        ax.bar(x - 0.27, [w[n + "_E"] for n in names], 0.27, color="#e6a23c", label="energy term only")
        ax.bar(x, [w[n + "_A"] for n in names], 0.27, color="#1f5fa8", label="direction term only")
        ax.bar(x + 0.27, [w[n] for n in names], 0.27, color="0.35", label="both (design)")
        ax.set_xticks(x, [LAB[n].replace(" ", "\n", 1) for n in names], fontsize=8.5)
        ax.set_ylabel("signal mass width IQR/1.35 [MeV]"); ax.set_ylim(0, 1.45 * np.nanmax(list(w.values())))
        ax.legend(fontsize=8.5, loc="upper left", bbox_to_anchor=(0, 0.86)); ts.label(ax, sub=f"{lab}, {r['candidates']:,} truth-matched cand.")
    fig.tight_layout(); ts.save(fig, "primer_mass_budget.png", out)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output-dir", type=Path, default=REPO / "presentations/calo_designs_20261205/figures")
    ap.add_argument("--only", nargs="*", default=["energy", "merging", "budget"])
    a = ap.parse_args()
    summary_path = a.output_dir.parent / "primer_summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    if "energy" in a.only:
        summary["photon_energy_quantiles"] = fig_energy(a.output_dir)
    if "merging" in a.only:
        summary["pi0_merging"] = fig_merging(a.output_dir)
    if "budget" in a.only:
        b = fig_budget(a.output_dir)
        if b:
            summary["mass_budget"] = b
    summary_path.write_text(json.dumps(summary, indent=1, default=float) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "mass_budget"}, indent=1, default=float)[:1500])


if __name__ == "__main__":
    main()
