#!/usr/bin/env python3
"""Z->bb pi0/eta rates and pair-reconstruction / mass-window veto power per v3 design.

Inputs
------
* Central Z->bb events (Winter2023 IDEA): first 1,000 events, as in the
  configuration-catalogue figures. Gives truth neutral rates and the integrated
  Z->bb veto fractions.
* Forced high-statistics Stage-0 samples: B0->pi0 pi0 (two chunks) and
  Lambda_b->Lambda pi0, plus Lambda_b->Lambda eta (one chunk). They supply the
  conditional mass-resolution curves versus neutral energy; the Z->bb sample
  supplies the physical spectrum and weighting.
* config/calo_designs_v3.json: energy, angular, merge and threshold rules.

Definition of the pair response
--------------------------------
Both truth photons must lie in |eta| <= 3. A pair is "resolved" when the v3
merge rule assigns the two photons to different clusters (2D eta-phi tower
membership for 0.02/0.01 towers; 5/10 mm distance at the ECAL face otherwise).
Energy and direction are smeared with the v3 terms; the two-photon mass is
reconstructed. "pair_reconstructed" requires both smeared energies > 0.2 GeV.
"vetoable" additionally requires the leading smeared photon > 2 GeV (the v3
candidate threshold) and the partner above the named neighbour threshold
(0.2 GeV for pi0, 1.0 GeV for eta). A mass window is centred on the PDG mass.
Overlap with other event photons, shower shapes, random-coincidence signal
loss and reconstruction efficiency are not modelled here.

Usage:
  env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
      studies/calo_designs/gg_neutral_veto_power.py
"""
import argparse
import glob
import json
import math
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "outputs/studies"
CENTRAL_BASE = Path("/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA")
V3_CONFIG = REPO / "config/calo_designs_v3.json"
BF_REF = REPO / "config/radiative_bf_reference.json"
DEFAULT_JSON = REPO / "docs/data/gg_neutral_veto_power_20261216.json"
DEFAULT_FIG = REPO / "studies/calo_designs/figures/gg_neutral_veto_power_20261216.png"
ZBB_N = 1000
FORCED_N = 3000
R_ECAL, Z_MAX = 2250.0, 2500.0
ETA_MAX = 3.0
PAIR_MIN_E = 0.2
CANDIDATE_MIN_E = 2.0
PARTNER_THRESHOLD = {111: 0.2, 221: 1.0}
PDG_MASS = {111: 0.1349768, 221: 0.547862}
WINDOWS_MEV = {111: [10, 20, 30, 50], 221: [20, 40, 60, 100]}
SPECIES = {111: "pi0", 221: "eta"}
DESIGN_NAMES = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
COLORS = {
    "idea_delphes": "#222222", "idea_crystal": "#1f77b4", "cld": "#d62728",
    "allegro": "#2ca02c", "grainita": "#9467bd", "best": "#7f7f7f",
}
MARKERS = {
    "idea_delphes": "o", "idea_crystal": "^", "cld": "v",
    "allegro": "s", "grainita": "D", "best": "*",
}
LABELS = {
    "idea_delphes": "IDEA ref (0.02 tower)",
    "idea_crystal": "IDEA crystal (10 mm)",
    "cld": "CLD (5 mm)",
    "allegro": "ALLEGRO (5 mm)",
    "grainita": "GRAiNITA (0.01 tower)",
    "best": "best (benchmark)",
}
E_BINS = np.array([2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 50.0])
E_THRESHOLDS = [2.0, 5.0, 10.0, 15.0, 20.0, 30.0]


def _wilson(k, n, z=1.0):
    if n <= 0:
        return None, None, None
    p = k / n
    den = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / den
    h = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return p, max(0.0, c - h), min(1.0, c + h)


def impact(px, py, pz, vx, vy, vz):
    """Vectorised ECAL front-face hit position (mm), following v3 geometry."""
    p = np.sqrt(px ** 2 + py ** 2 + pz ** 2)
    ux, uy, uz = px / p, py / p, pz / p
    a = ux ** 2 + uy ** 2
    b = 2.0 * (vx * ux + vy * uy)
    c = vx ** 2 + vy ** 2 - R_ECAL ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(a > 1e-12, (-b + np.sqrt(np.maximum(b * b - 4 * a * c, 0.0))) / (2 * a), 1e12)
        z = vz + t * uz
        t = np.where(np.abs(z) > Z_MAX, (np.where(uz > 0, Z_MAX, -Z_MAX) - vz) / uz, t)
    return np.stack([vx + t * ux, vy + t * uy, vz + t * uz], axis=1)


def load_truth_pairs(path, pdgs=(111, 221), n=3000):
    """Truth pi0/eta pairs with photon directions, acceptance and v3 merge flags."""
    br = [
        "Particle/Particle.PDG", "Particle/Particle.momentum.x", "Particle/Particle.momentum.y",
        "Particle/Particle.momentum.z", "Particle/Particle.daughters_begin",
        "Particle/Particle.daughters_end", "Particle#1/Particle#1.index",
        "Particle/Particle.vertex.x", "Particle/Particle.vertex.y", "Particle/Particle.vertex.z",
        "Particle/Particle.generatorStatus",
    ]
    tree = uproot.open(path)["events"].arrays(br, entry_stop=n, library="ak")
    rows = []
    for ev in range(len(tree)):
        pdg = np.asarray(tree[br[0]][ev], dtype=np.int64)
        px, py, pz = (np.asarray(tree[b][ev], dtype=float) for b in br[1:4])
        db, de, dix = (np.asarray(tree[b][ev], dtype=np.int64) for b in br[4:7])
        vx, vy, vz = (np.asarray(tree[b][ev], dtype=float) for b in br[7:10])
        status = np.asarray(tree[br[10]][ev], dtype=np.int64)
        for pid in pdgs:
            for i in np.where(pdg == pid)[0]:
                ds = dix[db[i]:de[i]]
                if len(ds) != 2 or not np.all(pdg[ds] == 22) or not np.all(status[ds] == 1):
                    continue
                p1 = np.array([px[ds[0]], py[ds[0]], pz[ds[0]]])
                p2 = np.array([px[ds[1]], py[ds[1]], pz[ds[1]]])
                e1, e2 = float(np.linalg.norm(p1)), float(np.linalg.norm(p2))
                if e1 <= 0 or e2 <= 0:
                    continue
                u1, u2 = p1 / e1, p2 / e2
                eta1 = float(np.arcsinh(u1[2] / np.hypot(u1[0], u1[1])))
                eta2 = float(np.arcsinh(u2[2] / np.hypot(u2[0], u2[1])))
                phi1 = float(np.arctan2(u1[1], u1[0]))
                phi2 = float(np.arctan2(u2[1], u2[0]))
                tower02 = (math.floor(eta1 / 0.02) == math.floor(eta2 / 0.02)
                           and math.floor(phi1 / 0.02) == math.floor(phi2 / 0.02))
                tower01 = (math.floor(eta1 / 0.01) == math.floor(eta2 / 0.01)
                           and math.floor(phi1 / 0.01) == math.floor(phi2 / 0.01))
                hit = impact(
                    np.array([px[ds[0]], px[ds[1]]]), np.array([py[ds[0]], py[ds[1]]]),
                    np.array([pz[ds[0]], pz[ds[1]]]),
                    np.array([vx[ds[0]], vx[ds[1]]]), np.array([vy[ds[0]], vy[ds[1]]]),
                    np.array([vz[ds[0]], vz[ds[1]]]),
                )
                dist_mm = float(np.linalg.norm(hit[0] - hit[1]))
                accepted = abs(eta1) <= ETA_MAX and abs(eta2) <= ETA_MAX
                rows.append([
                    pid, e1 + e2, e1, e2, u1[0], u1[1], u1[2], u2[0], u2[1], u2[2],
                    eta1, phi1, eta2, phi2, accepted, tower02, tower01, dist_mm,
                ])
    cols = ("pid", "E", "e1", "e2", "u1x", "u1y", "u1z", "u2x", "u2y", "u2z",
            "eta1", "phi1", "eta2", "phi2", "accepted", "tower02", "tower01", "dist_mm")
    if not rows:
        return {c: np.array([]) for c in cols}
    arr = np.asarray(rows, dtype=float)
    out = {c: arr[:, i] for i, c in enumerate(cols)}
    out["pid"] = out["pid"].astype(int)
    out["accepted"] = out["accepted"] > 0.5
    for c in ("tower02", "tower01"):
        out[c] = out[c] > 0.5
    return out


def _merged(pairs, cfg):
    if cfg["merge_mode"] == "tower":
        s = cfg["merge_size"]
        if abs(s - 0.02) < 1e-9:
            return pairs["tower02"]
        if abs(s - 0.01) < 1e-9:
            return pairs["tower01"]
        return ((np.floor(pairs["eta1"] / s) == np.floor(pairs["eta2"] / s))
                & (np.floor(pairs["phi1"] / s) == np.floor(pairs["phi2"] / s)))
    return pairs["dist_mm"] < float(cfg["merge_size"])


def smear_pairs(pairs, cfg, rng, energy_smear=True, angle_smear=True):
    """Smear resolved truth pairs and return reconstructed invariant masses and flags."""
    n = len(pairs["E"])
    if n == 0:
        z = np.zeros(0, dtype=bool)
        return {"m": np.zeros(0), "Es1": np.zeros(0), "Es2": np.zeros(0),
                "resolved": z, "pair_reco": z, "vetoable": z, "merged": z}
    e1, e2 = pairs["e1"], pairs["e2"]
    if energy_smear:
        sig1 = np.sqrt(cfg["stochastic"] ** 2 * e1 + cfg["constant"] ** 2 * e1 ** 2 + cfg["electronics"] ** 2)
        sig2 = np.sqrt(cfg["stochastic"] ** 2 * e2 + cfg["constant"] ** 2 * e2 ** 2 + cfg["electronics"] ** 2)
        es1 = np.maximum(e1 + sig1 * rng.standard_normal(n), 1e-3)
        es2 = np.maximum(e2 + sig2 * rng.standard_normal(n), 1e-3)
    else:
        es1, es2 = e1.copy(), e2.copy()
    u1 = np.stack([pairs["u1x"], pairs["u1y"], pairs["u1z"]], axis=1)
    u2 = np.stack([pairs["u2x"], pairs["u2y"], pairs["u2z"]], axis=1)
    if angle_smear:
        if cfg.get("angular", 0.0) < 0:
            s = cfg["merge_size"]
            eta1s = (np.floor(pairs["eta1"] / s) + rng.random(n)) * s
            phi1s = (np.floor(pairs["phi1"] / s) + rng.random(n)) * s
            eta2s = (np.floor(pairs["eta2"] / s) + rng.random(n)) * s
            phi2s = (np.floor(pairs["phi2"] / s) + rng.random(n)) * s
            th1 = 2.0 * np.arctan(np.exp(-eta1s))
            th2 = 2.0 * np.arctan(np.exp(-eta2s))
            u1 = np.stack([np.sin(th1) * np.cos(phi1s), np.sin(th1) * np.sin(phi1s), np.cos(th1)], axis=1)
            u2 = np.stack([np.sin(th2) * np.cos(phi2s), np.sin(th2) * np.sin(phi2s), np.cos(th2)], axis=1)
        else:
            a, b, c = cfg.get("angular_a", 0.0), cfg.get("angular_b", 0.0), cfg.get("angular_c", 0.0)
            st1 = 1e-3 * np.sqrt(a * a / np.maximum(es1, 0.01) + b * b / np.maximum(es1, 0.01) ** 2 + c * c)
            st2 = 1e-3 * np.sqrt(a * a / np.maximum(es2, 0.01) + b * b / np.maximum(es2, 0.01) ** 2 + c * c)
            u1 = u1 + st1[:, None] * rng.standard_normal((n, 3))
            u2 = u2 + st2[:, None] * rng.standard_normal((n, 3))
            u1 /= np.linalg.norm(u1, axis=1, keepdims=True)
            u2 /= np.linalg.norm(u2, axis=1, keepdims=True)
    dot = np.clip(np.sum(u1 * u2, axis=1), -1.0, 1.0)
    m = np.sqrt(np.maximum(2.0 * es1 * es2 * (1.0 - dot), 0.0))
    merged = _merged(pairs, cfg)
    resolved = pairs["accepted"] & ~merged
    pair_reco = resolved & (es1 > PAIR_MIN_E) & (es2 > PAIR_MIN_E)
    lead, sub = np.maximum(es1, es2), np.minimum(es1, es2)
    partner_t = np.where(pairs["pid"] == 111, PARTNER_THRESHOLD[111], PARTNER_THRESHOLD[221])
    vetoable = pair_reco & (lead > CANDIDATE_MIN_E) & (sub > partner_t)
    return {"m": m, "Es1": es1, "Es2": es2, "resolved": resolved,
            "pair_reco": pair_reco, "vetoable": vetoable, "merged": merged}


def _resolution_rows(energy, m, use, edges):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = use & (energy >= lo) & (energy < hi)
        n = int(sel.sum())
        if n < 20:
            rows.append({"lo_GeV": float(lo), "hi_GeV": float(hi),
                         "center_GeV": float(math.sqrt(lo * hi)), "n": n,
                         "sigma68_MeV": None, "median_mass_MeV": None,
                         "err_low_MeV": None, "err_high_MeV": None})
            continue
        q16, q50, q84 = np.percentile(1000.0 * m[sel], [16, 50, 84])
        sig = 0.5 * (q84 - q16)
        rows.append({"lo_GeV": float(lo), "hi_GeV": float(hi),
                     "center_GeV": float(math.sqrt(lo * hi)), "n": n,
                     "sigma68_MeV": float(sig), "median_mass_MeV": float(q50),
                     "err_low_MeV": float(q50 - q16), "err_high_MeV": float(q84 - q50)})
    return rows


def _zbb_species_stats(pairs, design_out, sp, design_name, rng):
    sel = pairs["pid"] == sp
    sub = {k: (v[sel] if isinstance(v, np.ndarray) else v) for k, v in pairs.items()}
    cfg = design_out["_cfg"]
    sm = smear_pairs(sub, cfg, rng)
    n_all = int(len(sub["E"]))
    n_gt2 = int((sub["E"] >= 2.0).sum())
    lead_true = np.maximum(sub["e1"], sub["e2"]) > CANDIDATE_MIN_E
    n_cand_truth = int(lead_true.sum())
    out = {
        "n_all": n_all,
        "n_above_2GeV": n_gt2,
        "n_leading_truth_gt_2GeV": n_cand_truth,
        "accepted_fraction_all": float(sub["accepted"].mean()) if n_all else None,
        "merged_fraction_all": float(sm["merged"].mean()) if n_all else None,
        "resolved_fraction_all": float(sm["resolved"].mean()) if n_all else None,
        "pair_reconstructed_fraction_all": float(sm["pair_reco"].mean()) if n_all else None,
        "vetoable_fraction_all": float(sm["vetoable"].mean()) if n_all else None,
        "vetoable_fraction_among_above_2GeV": float(sm["vetoable"].sum() / n_gt2) if n_gt2 else None,
        "windows": {},
    }
    m0 = PDG_MASS[sp]
    for w_mev in WINDOWS_MEV[sp]:
        inwin = np.abs(sm["m"] - m0) <= w_mev / 1000.0
        k_all = int((sm["vetoable"] & inwin).sum())
        n_veto = int(sm["vetoable"].sum())
        k_pair = int((sm["pair_reco"] & inwin).sum())
        n_pair = int(sm["pair_reco"].sum())
        p_all, lo_all, hi_all = _wilson(k_all, n_all)
        p_veto, lo_veto, hi_veto = _wilson(k_all, n_veto)
        p_pair, lo_pair, hi_pair = _wilson(k_pair, n_pair)
        out["windows"][str(w_mev)] = {
            "half_width_MeV": w_mev,
            "pass_all": k_all, "n_all": n_all,
            "veto_fraction_all": p_all, "veto_fraction_all_wilson_low": lo_all,
            "veto_fraction_all_wilson_high": hi_all,
            "pass_among_vetoable": k_all, "n_vetoable": n_veto,
            "veto_fraction_among_vetoable": p_veto,
            "veto_fraction_among_vetoable_wilson_low": lo_veto,
            "veto_fraction_among_vetoable_wilson_high": hi_veto,
            "pass_among_pair_reconstructed": k_pair, "n_pair_reconstructed": n_pair,
            "window_eff_among_pair_reconstructed": p_pair,
        }
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-json", type=Path, default=DEFAULT_JSON)
    ap.add_argument("--out-fig", type=Path, default=DEFAULT_FIG)
    ap.add_argument("--zbb-events", type=int, default=ZBB_N)
    ap.add_argument("--forced-events", type=int, default=FORCED_N)
    args = ap.parse_args()

    designs = {d["name"]: d for d in json.loads(V3_CONFIG.read_text())["designs"]}
    ref = json.loads(BF_REF.read_text())
    n_zbb_expected = float(ref["N_Z"]["value"] if isinstance(ref["N_Z"], dict) else ref["N_Z"]) * \
        float(ref["B_Zbb"]["value"] if isinstance(ref["B_Zbb"], dict) else ref["B_Zbb"])
    zbb_files = sorted(glob.glob(str(CENTRAL_BASE / "p8_ee_Zbb_ecm91/events_*.root")))
    if not zbb_files:
        raise FileNotFoundError("no central Z->bb events found")
    zbb_path = Path(zbb_files[0])
    zbb = load_truth_pairs(zbb_path, n=args.zbb_events)

    forced_pi0_sources = sorted(
        glob.glob(str(OUT / "b2gammagamma_v5_calo_100k/stage0/bd2pi0pi0/chunks/*.root"))
    )[:2] + [
        "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/"
        "chunks/Lb2LambdaPi0Physics_nev1000000_chunk0_IDEA_edm4hep.root"
    ]
    forced_pi0_sources = [p for p in forced_pi0_sources if Path(p).exists()]
    eta_path = Path(
        "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/"
        "chunks/Lb2LambdaEtaPhysics_nev1000000_chunk0_IDEA_edm4hep.root"
    )
    if not forced_pi0_sources:
        raise FileNotFoundError("no forced pi0 Stage-0 inputs found")
    if not eta_path.exists():
        raise FileNotFoundError(str(eta_path))
    forced_pi0_parts = [load_truth_pairs(p, pdgs=(111,), n=args.forced_events) for p in forced_pi0_sources]
    forced_pi0 = concat_dicts(forced_pi0_parts)
    forced_eta = load_truth_pairs(eta_path, pdgs=(221,), n=args.forced_events)

    # Neutral rates in Z->bb.
    rates = {}
    for sp in (111, 221):
        sel = zbb["pid"] == sp
        e = zbb["E"][sel]
        e1, e2 = zbb["e1"][sel], zbb["e2"][sel]
        n = int(sel.sum())
        rate_ev = n / float(args.zbb_events)
        thresholds = {}
        for cut in E_THRESHOLDS:
            k = int((e >= cut).sum())
            thresholds[str(cut)] = {
                "n": k, "per_zbb_event": k / float(args.zbb_events),
                "expected_tera_z": k / float(args.zbb_events) * n_zbb_expected,
            }
        k_lead = int((np.maximum(e1, e2) > CANDIDATE_MIN_E).sum())
        rates[SPECIES[sp]] = {
            "n": n, "per_zbb_event": rate_ev,
            "expected_tera_z": rate_ev * n_zbb_expected,
            "median_E_GeV": float(np.median(e)) if n else None,
            "mean_E_GeV": float(np.mean(e)) if n else None,
            "n_leading_photon_gt_2GeV": k_lead,
            "fraction_leading_photon_gt_2GeV": (k_lead / n) if n else None,
            "energy_thresholds": thresholds,
        }

    # Detector response and veto fractions on Z->bb.
    design_results = {}
    for di, name in enumerate(DESIGN_NAMES):
        cfg = designs[name]
        zbb_out = {"design": name, "_cfg": cfg}
        for sp in (111, 221):
            rng = np.random.default_rng(20261216 + 100 * di + sp)
            zbb_out[SPECIES[sp]] = _zbb_species_stats(zbb, zbb_out, sp, name, rng)
        design_results[name] = zbb_out

    # Conditional mass-resolution curves versus energy from high-stat forced truth.
    resolution = {}
    for di, name in enumerate(DESIGN_NAMES):
        cfg = designs[name]
        resolution[name] = {}
        for sp, pairs in ((111, forced_pi0), (221, forced_eta)):
            rng = np.random.default_rng(20261217 + 100 * di + sp)
            sm = smear_pairs(pairs, cfg, rng)
            use = sm["pair_reco"] & (pairs["E"] >= E_BINS[0])
            rows = _resolution_rows(pairs["E"], sm["m"], use, E_BINS)
            resolution[name][SPECIES[sp]] = rows

    # Figure: resolution vs energy (top), Z->bb veto power vs mass-window width (bottom).
    out_fig = args.out_fig
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(13.4, 8.7), dpi=150)
    gs = fig.add_gridspec(2, 2, hspace=0.30, wspace=0.20)
    a_pi_res = fig.add_subplot(gs[0, 0])
    a_eta_res = fig.add_subplot(gs[0, 1])
    a_pi_veto = fig.add_subplot(gs[1, 0])
    a_eta_veto = fig.add_subplot(gs[1, 1])
    for name in DESIGN_NAMES:
        col, mk = COLORS[name], MARKERS[name]
        for ax, sp, title in ((a_pi_res, "pi0", r"(a) $\pi^0$ mass resolution vs energy"),
                              (a_eta_res, "eta", r"(b) $\eta$ mass resolution vs energy")):
            rows = [r for r in resolution[name][sp] if r["sigma68_MeV"] is not None]
            ax.plot([r["center_GeV"] for r in rows], [r["sigma68_MeV"] for r in rows],
                    color=col, marker=mk, ms=4.5, lw=1.5, label=LABELS[name])
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(2.0, 50.0)
            ax.set_xlabel("Truth neutral energy [GeV]")
            ax.set_title(title, fontsize=9.5)
            ax.grid(True, which="both", alpha=0.2)
        for ax, sp, title in ((a_pi_veto, "pi0", r"(c) Z$\to b\bar b$ $\pi^0$: vetoed fraction vs mass window"),
                              (a_eta_veto, "eta", r"(d) Z$\to b\bar b$ $\eta$: vetoed fraction vs mass window")):
            sp_py = "pi0" if sp == "pi0" else "eta"
            ws = WINDOWS_MEV[111 if sp == "pi0" else 221]
            y, elo, ehi = [], [], []
            for w in ws:
                d = design_results[name][sp_py]["windows"][str(w)]
                val = 100.0 * d["veto_fraction_all"]
                lo = 100.0 * (d["veto_fraction_all"] - d["veto_fraction_all_wilson_low"])
                hi = 100.0 * (d["veto_fraction_all_wilson_high"] - d["veto_fraction_all"])
                y.append(val); elo.append(lo); ehi.append(hi)
            ax.errorbar(ws, y, yerr=[elo, ehi], color=col, marker=mk, ms=4.5, lw=1.5,
                        capsize=2.0, label=f"{LABELS[name]} (vetoable {100*design_results[name][sp_py]['vetoable_fraction_all']:.1f}%)")
            ax.set_xlabel("Mass-window half-width [MeV]")
            ax.set_title(title, fontsize=9.5)
            ax.grid(True, alpha=0.2)
    a_pi_res.set_ylabel(r"$\sigma_{68}(m_{\gamma\gamma})$ [MeV]")
    a_eta_res.set_ylabel(r"$\sigma_{68}(m_{\gamma\gamma})$ [MeV]")
    a_pi_veto.set_ylabel("% of all Z→bb neutrals vetoed")
    a_eta_veto.set_ylabel("% of all Z→bb neutrals vetoed")
    a_pi_res.legend(fontsize=6.8, ncol=1, frameon=True, loc="upper left")
    a_eta_res.legend(fontsize=6.8, ncol=1, frameon=True, loc="upper left")
    a_pi_veto.legend(fontsize=6.3, ncol=1, frameon=True, loc="upper left")
    a_eta_veto.legend(fontsize=6.3, ncol=1, frameon=True, loc="upper left")
    fig.suptitle(r"$\pi^0/\eta$ rates and veto power per v3 detector scenario", fontsize=12, y=0.985)
    fig.text(0.5, 0.948,
             "Top: forced high-stat truth pairs smeared with v3 energy/angle terms and resolved with v3 merge rules; "
             "σ68 is half the 16–84% interval. Bottom: first 1,000 Z→bb events; vetoable = lead photon >2 GeV, "
             "partner >0.2 GeV (π0) / >1.0 GeV (η), mass window around PDG. Truth-level; no signal random-veto loss.",
             ha="center", va="top", fontsize=7.1, color="#333")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.075)
    fig.savefig(out_fig, bbox_inches="tight")
    plt.close(fig)

    payload = {
        "date": "2026-12-16",
        "provenance": {
            "zbb_file": str(zbb_path),
            "zbb_events_read": args.zbb_events,
            "forced_pi0_files": [str(p) for p in forced_pi0_sources],
            "forced_eta_file": str(eta_path),
            "forced_events_per_chunk": args.forced_events,
            "detector_config": str(V3_CONFIG),
            "normalization": {
                "N_Z": ref["N_Z"], "B_Zbb": ref["B_Zbb"],
                "N_Zbb_expected": n_zbb_expected,
            },
            "merge_rules": "v3: 2D eta-phi towers 0.02/0.01; ECAL-face distance 5/10 mm",
            "smearing": "v3 energy resolution, v3 angular formula or uniform tower; independent per photon",
            "energy_thresholds": {
                "acceptance_abs_eta": ETA_MAX, "pair_both_gt_GeV": PAIR_MIN_E,
                "candidate_lead_gt_GeV": CANDIDATE_MIN_E,
                "partner_threshold_GeV": {"pi0": PARTNER_THRESHOLD[111], "eta": PARTNER_THRESHOLD[221]},
            },
            "mass_windows_half_width_MeV": {"pi0": WINDOWS_MEV[111], "eta": WINDOWS_MEV[221]},
            "caveat": "Truth-level pair response; no other event photons, shower shape, reconstruction inefficiency "
                      "or random-coincidence signal loss. Zero counts are sample statements. Resolution curves use "
                      "forced high-stat samples; Z->bb rates/veto fractions use first 1,000 central events.",
        },
        "rates": rates,
        "designs": {
            name: {k: v for k, v in d.items() if not k.startswith("_")}
            for name, d in design_results.items()
        },
        "resolution_curves": {
            "energy_bins_GeV": E_BINS.tolist(),
            "designs": resolution,
        },
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"wrote {out_fig}")
    print(f"wrote {args.out_json}")
    for sp in ("pi0", "eta"):
        r = rates[sp]
        print(f"{sp}: n={r['n']} per Z->bb={r['per_zbb_event']:.4g} Tera-Z={r['expected_tera_z']:.3g} "
              f"median={r['median_E_GeV']:.3g} GeV lead>2={100*r['fraction_leading_photon_gt_2GeV']:.1f}%")
    for name in DESIGN_NAMES:
        for sp in ("pi0", "eta"):
            d = design_results[name][sp]
            ws = WINDOWS_MEV[111 if sp == "pi0" else 221]
            vals = " ".join(f"W{w}:{100*d['windows'][str(w)]['veto_fraction_all']:.2f}%"
                            f"({100*d['windows'][str(w)]['veto_fraction_among_vetoable']:.1f}%)" for w in ws)
            print(f"{name:13s} {sp:3s} vetoable={100*d['vetoable_fraction_all']:.2f}% "
                  f"pair_reco={100*d['pair_reconstructed_fraction_all']:.2f}% {vals}")


def concat_dicts(ds):
    keys = ds[0].keys()
    out = {}
    for k in keys:
        if k == "pid":
            out[k] = np.concatenate([d[k] for d in ds]).astype(int)
        elif k in ("accepted", "tower02", "tower01"):
            out[k] = np.concatenate([d[k] for d in ds]).astype(bool)
        else:
            out[k] = np.concatenate([d[k] for d in ds])
    return out


if __name__ == "__main__":
    main()
