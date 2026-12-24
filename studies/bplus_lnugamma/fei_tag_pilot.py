#!/usr/bin/env python3
"""1k FEI-like hadronic-tag pilot for B+ -> l+ nu gamma.

Question
--------
How often can the *opposite* B in a Z -> b bbar event be fully reconstructed
as a hadronic B- tag, and does the event missing momentum reproduce the true
neutrino four-momentum?

This is deliberately a **pilot**, not the final FEI.  It uses only
``ReconstructedParticles`` and ``EFlowTrack``-derived information from the
Delphes EDM4hep file; no generator truth enters candidate building.  Truth is
attached after the candidates are built and is used only for efficiency,
purity and closure labels.

Tag channels (charge conjugate of the B- is not used; the signal is B+):
  B- -> D0 pi-,  D*0 pi-,  D0 rho-,  D*0 rho-
  D0 -> K pi (both mass hypotheses; Delphes has no hadron PID)
  D*0 -> D0 gamma or D0 pi0
  rho- -> pi- pi0
  pi0 -> gamma gamma

The pilot reports
  * tag fraction per B- event and per all events,
  * truth-matched tag efficiency and candidate purity,
  * tag-mass resolution,
  * event missing-energy/momentum/mass closure against generator neutrinos.

Usage
-----
  python3 studies/bplus_lnugamma/fei_tag_pilot.py \
      --out-dir outputs/studies/bplus_lnugamma/fei_tag_pilot_1k
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import uproot

_HERE = Path(__file__).resolve().parent
REPO = _HERE.parents[1]
sys.path.insert(0, str(_HERE))

from central_loose import (  # noqa: E402
    Event,
    build_mc_record,
    is_b_hadron,
    load_block,
    thrust_axis,
)

M_D0 = 1.86484
M_DSTAR0 = 2.00685
M_B_MINUS = 5.27934
M_K = 0.493677
M_PI = 0.13957039
M_PI0 = 0.1349768
M_RHO = 0.77526
SQRT_S_Z = 91.188

PHOTON_MIN_E = 0.15
TRACK_MIN_PT = 0.20
D0_WINDOW = 0.060
PI0_WINDOW = 0.025
DSTAR_DIFF_WINDOW = (0.115, 0.175)
RHO_WINDOW = (0.55, 0.95)
B_WINDOW = 0.30
MAX_D0 = 60
MAX_PI0 = 60
MAX_DSTAR = 120
MAX_RHO = 120
MAX_TAG = 40

DEFAULT_SIGNAL = [
    REPO / "outputs/studies/bplus_lnugamma_phsp_pilot_v2/stage0/"
    "bplus2enugamma_phsp/chunks/bplus2enugamma_phsp_nev500_chunk0_IDEA_edm4hep.root",
    REPO / "outputs/studies/bplus_lnugamma_phsp_pilot_v2/stage0/"
    "bplus2munugamma_phsp/chunks/bplus2munugamma_phsp_nev500_chunk0_IDEA_edm4hep.root",
]
DEFAULT_ZBB = (
    "/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/"
    "p8_ee_Zbb_ecm91/events_000083138.root"
)

# --------------------------------------------------------------------------
# pure four-vector helpers
# --------------------------------------------------------------------------


def p4_from_momentum(px: float, py: float, pz: float, mass: float):
    p2 = px * px + py * py + pz * pz
    return (math.sqrt(max(p2 + mass * mass, 0.0)), px, py, pz)


def p4_of(x):
    """Accept either the local ``p`` field or a ready ``p4`` tuple."""
    return x["p4"] if "p4" in x else x["p"]


def p4_add(a, b):
    return tuple(a[k] + b[k] for k in range(4))


def mass_of(p4) -> float:
    e, px, py, pz = p4
    m2 = e * e - px * px - py * py - pz * pz
    return math.sqrt(max(m2, 0.0))


def m2_of(p4) -> float:
    e, px, py, pz = p4
    return e * e - px * px - py * py - pz * pz


def pt_of(p4) -> float:
    return math.hypot(p4[1], p4[2])


def p_of(p4) -> float:
    return math.sqrt(p4[1] ** 2 + p4[2] ** 2 + p4[3] ** 2)


def delta_r(a, b) -> float:
    eta_a = math.asinh(a[3] / max(math.hypot(a[1], a[2]), 1e-12))
    eta_b = math.asinh(b[3] / max(math.hypot(b[1], b[2]), 1e-12))
    phi_a = math.atan2(a[2], a[1])
    phi_b = math.atan2(b[2], b[1])
    dphi = abs((phi_a - phi_b + math.pi) % (2.0 * math.pi) - math.pi)
    return math.hypot(eta_a - eta_b, dphi)


def d0_mass_hypotheses(t1, t2):
    """Return [(mass, assignment, p4)] for an opposite-charge K/pi pair."""
    out = []
    for m1, m2, assignment in (
        (M_K, M_PI, "Kpi"),
        (M_PI, M_K, "piK"),
        (M_K, M_K, "KK"),
        (M_PI, M_PI, "pipi"),
    ):
        p1 = p4_from_momentum(t1["px"], t1["py"], t1["pz"], m1)
        p2 = p4_from_momentum(t2["px"], t2["py"], t2["pz"], m2)
        p = p4_add(p1, p2)
        out.append((mass_of(p), assignment, p))
    return out


def _finite(v, default=0.0):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return default
    return x if math.isfinite(x) else default


def wilson_interval(k: int, n: int, z: float = 1.959963984540054):
    """Wilson score interval for a binomial fraction."""
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return (max(0.0, centre - half), min(1.0, centre + half))


def _round(v, nd=6):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return ""
    return round(x, nd) if math.isfinite(x) else ""


# --------------------------------------------------------------------------
# candidate building (no truth)
# --------------------------------------------------------------------------


def _track(ev, i):
    if int(ev.typ[i]) != 0 or abs(float(ev.charge[i])) < 0.5:
        return None
    p = p4_from_momentum(ev.px[i], ev.py[i], ev.pz[i], M_PI)
    if pt_of(p) < TRACK_MIN_PT:
        return None
    return {
        "index": int(i),
        "charge": int(round(float(ev.charge[i]))),
        "px": float(ev.px[i]),
        "py": float(ev.py[i]),
        "pz": float(ev.pz[i]),
        "p": p,
        "track_indices": [int(i)],
        "photon_indices": [],
    }


def _photon(ev, i):
    if int(ev.typ[i]) != 22 or float(ev.e[i]) < PHOTON_MIN_E:
        return None
    p = (float(ev.e[i]), float(ev.px[i]), float(ev.py[i]), float(ev.pz[i]))
    if pt_of(p) < 0.05:
        return None
    return {"index": int(i), "p": p}


def build_d0s(tracks, pi0s=()):
    out = []
    seen = set()
    for a in range(len(tracks)):
        for b in range(a + 1, len(tracks)):
            t1, t2 = tracks[a], tracks[b]
            if t1["charge"] == t2["charge"]:
                continue
            pair = tuple(sorted((t1["index"], t2["index"])))
            if pair in seen:
                continue
            seen.add(pair)
            best = min(
                d0_mass_hypotheses(t1, t2),
                key=lambda x: abs(x[0] - M_D0),
            )
            m, assignment, p = best
            if abs(m - M_D0) > D0_WINDOW:
                continue
            if pt_of(p) < 0.7:
                continue
            out.append({
                "p4": p, "mass": m, "assignment": assignment,
                "track_indices": [t1["index"], t2["index"]],
                "charge": 0,
            })
    # D0 -> K pi pi0: the most common reconstructible D0 mode after K pi.
    # The pi0 is made from two photons and the charged pair is again tried
    # with both K/pi assignments.  This is still truth-blind.
    for pi0 in pi0s:
        for a in range(len(tracks)):
            for b in range(a + 1, len(tracks)):
                t1, t2 = tracks[a], tracks[b]
                if t1["charge"] == t2["charge"]:
                    continue
                best = min(
                    d0_mass_hypotheses(t1, t2),
                    key=lambda x: abs(x[0] - M_D0),
                )
                m_ch, assignment, p_ch = best
                p = p4_add(p_ch, pi0["p4"])
                m = mass_of(p)
                if abs(m - M_D0) > D0_WINDOW:
                    continue
                key = ("3body", tuple(sorted((t1["index"], t2["index"]))),
                       tuple(sorted(pi0["photon_indices"])))
                if key in seen:
                    continue
                seen.add(key)
                out.append({
                    "p4": p, "mass": m, "assignment": assignment + "+pi0",
                    "track_indices": [t1["index"], t2["index"]],
                    "photon_indices": list(pi0["photon_indices"]),
                    "charge": 0,
                })
    out.sort(key=lambda x: abs(x["mass"] - M_D0))
    return out[:MAX_D0]


def build_pi0s(photons):
    out = []
    for a in range(len(photons)):
        for b in range(a + 1, len(photons)):
            p = p4_add(photons[a]["p"], photons[b]["p"])
            m = mass_of(p)
            if abs(m - M_PI0) > PI0_WINDOW:
                continue
            if pt_of(p) < 0.05:
                continue
            out.append({
                "p4": p, "mass": m,
                "photon_indices": [photons[a]["index"], photons[b]["index"]],
            })
    out.sort(key=lambda x: abs(x["mass"] - M_PI0))
    return out[:MAX_PI0]


def build_dstars(d0s, photons, pi0s):
    out = []
    seen = set()
    for d0 in d0s:
        for g in photons:
            p = p4_add(d0["p4"], g["p"])
            dm = mass_of(p) - d0["mass"]
            if not (DSTAR_DIFF_WINDOW[0] <= dm <= DSTAR_DIFF_WINDOW[1]):
                continue
            key = ("D0gamma", tuple(d0["track_indices"]), g["index"])
            if key in seen:
                continue
            seen.add(key)
            out.append({
                "p4": p, "mass": mass_of(p), "dm": dm,
                "mode": "D0gamma",
                "d0": d0, "photon_indices": [g["index"]],
                "track_indices": d0["track_indices"],
            })
        for pi0 in pi0s:
            p = p4_add(d0["p4"], pi0["p4"])
            dm = mass_of(p) - d0["mass"]
            if not (DSTAR_DIFF_WINDOW[0] <= dm <= DSTAR_DIFF_WINDOW[1]):
                continue
            key = ("D0pi0", tuple(d0["track_indices"]),
                   tuple(pi0["photon_indices"]))
            if key in seen:
                continue
            seen.add(key)
            out.append({
                "p4": p, "mass": mass_of(p), "dm": dm,
                "mode": "D0pi0",
                "d0": d0, "photon_indices": pi0["photon_indices"],
                "track_indices": d0["track_indices"],
            })
    out.sort(key=lambda x: abs(x["mass"] - M_DSTAR0))
    return out[:MAX_DSTAR]


def build_rhos(tracks, pi0s):
    out = []
    seen = set()
    for t in tracks:
        if t["charge"] != -1:
            continue
        for pi0 in pi0s:
            p = p4_add(t["p"], pi0["p4"])
            m = mass_of(p)
            if not (RHO_WINDOW[0] <= m <= RHO_WINDOW[1]):
                continue
            key = (t["index"], tuple(pi0["photon_indices"]))
            if key in seen:
                continue
            seen.add(key)
            out.append({
                "p4": p, "mass": m,
                "track_indices": [t["index"]],
                "photon_indices": pi0["photon_indices"],
            })
    out.sort(key=lambda x: abs(x["mass"] - M_RHO))
    return out[:MAX_RHO]


def build_tag_candidates(d0s, dstars, pions, rhos):
    """Build B- candidates with total charge -1."""
    out = []
    seen = set()

    def add(mode, parent, meson, extra, p4):
        m = mass_of(p4)
        if abs(m - M_B_MINUS) > B_WINDOW:
            return
        tracks = list(meson["track_indices"]) + list(extra["track_indices"])
        photons = list(meson.get("photon_indices", [])) + \
            list(extra.get("photon_indices", []))
        key = (mode, tuple(sorted(tracks)), tuple(sorted(photons)))
        if key in seen:
            return
        seen.add(key)
        out.append({
            "mode": mode, "p4": p4, "mass": m, "charge": -1,
            "track_indices": sorted(set(tracks)),
            "photon_indices": sorted(set(photons)),
            "meson_mass": parent["mass"],
            "meson_dm": parent.get("dm"),
            "extra_mass": extra["mass"] if mode.endswith("rho") else None,
        })

    for d0 in d0s:
        for pi in pions:
            if pi["charge"] != -1:
                continue
            add("D0pi", d0, d0, pi, p4_add(d0["p4"], p4_of(pi)))
        for rho in rhos:
            add("D0rho", d0, d0, rho, p4_add(d0["p4"], rho["p4"]))
    for ds in dstars:
        for pi in pions:
            if pi["charge"] != -1:
                continue
            add("Dst0pi", ds, ds, pi, p4_add(ds["p4"], p4_of(pi)))
        for rho in rhos:
            add("Dst0rho", ds, ds, rho, p4_add(ds["p4"], rho["p4"]))

    out.sort(key=lambda x: (abs(x["mass"] - M_B_MINUS), x["mode"]))
    return out[:MAX_TAG]


# --------------------------------------------------------------------------
# truth attachment and event closure
# --------------------------------------------------------------------------


def _assoc_map(ev) -> dict[int, int]:
    assoc = {}
    for r, m in zip(ev.assoc_r, ev.assoc_m):
        assoc.setdefault(int(r), int(m))
    return assoc


def truth_b_for_rp(ev, mc, assoc, rp_index):
    """Nearest b-hadron ancestor for a reconstructed particle, if any."""
    m = assoc.get(int(rp_index))
    if m is None:
        return None, None
    bidx, bpdg = mc.nearest_b(m)
    return bidx, bpdg


def label_candidate(ev, mc, assoc, cand):
    """Attach same-B truth labels after the candidate is built."""
    rp_indices = set(cand["track_indices"]) | set(cand["photon_indices"])
    bset = set()
    missing = 0
    for rp in rp_indices:
        bidx, bpdg = truth_b_for_rp(ev, mc, assoc, rp)
        if bidx is None:
            missing += 1
        else:
            bset.add(int(bidx))
    cand["truth_n_daughters"] = len(rp_indices)
    cand["truth_n_unassociated"] = missing
    cand["truth_n_b_ancestors"] = len(bset)
    cand["truth_same_b"] = int(len(bset) == 1 and missing == 0)
    cand["truth_b_index"] = int(next(iter(bset))) if len(bset) == 1 else None
    cand["truth_b_pdg"] = (
        int(mc.pdg[next(iter(bset))]) if len(bset) == 1 else None
    )
    cand["truth_matched_tag"] = int(
        cand["truth_same_b"] == 1 and cand["truth_b_pdg"] == -521
    )
    return cand


def event_closure(ev, mc):
    """Event-level missing four-momentum and generator-neutrino reference."""
    sum_e = float(np.sum(ev.e))
    sum_px = float(np.sum(ev.px))
    sum_py = float(np.sum(ev.py))
    sum_pz = float(np.sum(ev.pz))
    e_miss = SQRT_S_Z - sum_e
    p_miss = (-sum_px, -sum_py, -sum_pz)
    m_miss2 = e_miss * e_miss - (p_miss[0] ** 2 + p_miss[1] ** 2 +
                                 p_miss[2] ** 2)
    m_miss = math.sqrt(max(m_miss2, 0.0))

    nu = [
        k for k, pdg in enumerate(mc.pdg)
        if abs(int(pdg)) in (12, 14, 16) and int(mc.status[k]) == 1
    ]
    true_e = 0.0
    true_px = true_py = true_pz = 0.0
    for k in nu:
        e, px, py, pz = mc.four_vector(k)
        true_e += e
        true_px += px
        true_py += py
        true_pz += pz
    true_m2 = true_e * true_e - true_px * true_px - \
        true_py * true_py - true_pz * true_pz
    true_m = math.sqrt(max(true_m2, 0.0))
    true_p = math.sqrt(true_px ** 2 + true_py ** 2 + true_pz ** 2)
    rec_p = math.sqrt(p_miss[0] ** 2 + p_miss[1] ** 2 + p_miss[2] ** 2)
    dp = math.sqrt((p_miss[0] - true_px) ** 2 +
                   (p_miss[1] - true_py) ** 2 +
                   (p_miss[2] - true_pz) ** 2)
    return {
        "e_miss": e_miss, "px_miss": p_miss[0], "py_miss": p_miss[1],
        "pz_miss": p_miss[2], "p_miss": rec_p, "m_miss2": m_miss2,
        "m_miss": m_miss,
        "n_true_neutrinos": len(nu),
        "true_e_miss": true_e, "true_p_miss": true_p,
        "true_m_miss2": true_m2, "true_m_miss": true_m,
        "e_miss_minus_true": e_miss - true_e,
        "p_miss_minus_true": dp,
    }


def _event_truth(mc):
    bminus = [k for k, pdg in enumerate(mc.pdg) if int(pdg) == -521]
    bplus = [k for k, pdg in enumerate(mc.pdg) if int(pdg) == 521]
    bhad = [k for k, pdg in enumerate(mc.pdg) if is_b_hadron(int(pdg))]
    return {
        "has_bminus": int(bool(bminus)),
        "has_bplus": int(bool(bplus)),
        "n_bminus": len(bminus),
        "n_bplus": len(bplus),
        "n_bhad": len(bhad),
        "bminus_indices": bminus,
        "bplus_indices": bplus,
    }


def analyse_event(ev, mc, cfg):
    tracks = [x for x in (_track(ev, i) for i in range(len(ev.typ))) if x]
    photons = [x for x in (_photon(ev, i) for i in range(len(ev.typ))) if x]
    pi0s = build_pi0s(photons)
    d0s = build_d0s(tracks, pi0s)
    dstars = build_dstars(d0s, photons, pi0s)
    rhos = build_rhos(tracks, pi0s)
    pions = [t for t in tracks if t["charge"] == -1]
    tags = build_tag_candidates(d0s, dstars, pions, rhos)

    assoc = _assoc_map(ev)
    for c in tags:
        label_candidate(ev, mc, assoc, c)

    truth = _event_truth(mc)
    closure = event_closure(ev, mc)
    best = tags[0] if tags else None
    truth_tags = [c for c in tags if c["truth_matched_tag"] == 1]
    best_truth = truth_tags[0] if truth_tags else None

    # B- tag mass resolution only for truth-matched candidates
    tag_dm = None
    tag_dp = None
    if best_truth is not None:
        bidx = best_truth["truth_b_index"]
        if bidx is not None:
            tag_dm = best_truth["mass"] - float(mc.mass[bidx])
            b4 = mc.four_vector(bidx)
            tag_dp = p_of(best_truth["p4"]) - p_of(b4)

    def tag_p4_fields(prefix, cand):
        if cand is None:
            return {
                f"{prefix}_e": "", f"{prefix}_px": "", f"{prefix}_py": "",
                f"{prefix}_pz": "", f"{prefix}_track_indices": "",
                f"{prefix}_photon_indices": "",
            }
        return {
            f"{prefix}_e": _round(cand["p4"][0]),
            f"{prefix}_px": _round(cand["p4"][1]),
            f"{prefix}_py": _round(cand["p4"][2]),
            f"{prefix}_pz": _round(cand["p4"][3]),
            f"{prefix}_track_indices": ";".join(
                str(x) for x in cand["track_indices"]),
            f"{prefix}_photon_indices": ";".join(
                str(x) for x in cand["photon_indices"]),
        }

    row = {
        "event_entry": ev.entry,
        "n_rp": len(ev.typ), "n_track": len(tracks),
        "n_photon": len(photons), "n_d0": len(d0s),
        "n_pi0": len(pi0s), "n_dstar": len(dstars), "n_rho": len(rhos),
        "n_tag": len(tags), "tagged": int(bool(tags)),
        "n_truth_tag": len(truth_tags),
        "tag_truth_matched": int(bool(truth_tags)),
        "best_tag_mode": best["mode"] if best else "",
        "best_tag_mass": _round(best["mass"]) if best else "",
        "best_tag_pt": _round(pt_of(best["p4"])) if best else "",
        "best_truth_tag_mass": _round(best_truth["mass"])
        if best_truth else "",
        "best_truth_tag_mode": best_truth["mode"] if best_truth else "",
        **tag_p4_fields("best_tag", best),
        **tag_p4_fields("best_truth_tag", best_truth),
        "tag_dm": _round(tag_dm) if tag_dm is not None else "",
        "tag_dp": _round(tag_dp) if tag_dp is not None else "",
        **truth,
        **{k: _round(v) for k, v in closure.items()},
    }
    # convert truth index lists to a compact CSV value and keep JSON-friendly
    row["bminus_indices"] = ";".join(str(x) for x in truth["bminus_indices"])
    row["bplus_indices"] = ";".join(str(x) for x in truth["bplus_indices"])
    return row, {
        "event_entry": ev.entry,
        "tags": tags,
        "truth": truth,
        "closure": closure,
        "track_indices": [t["index"] for t in tracks],
        "photon_indices": [g["index"] for g in photons],
    }


# --------------------------------------------------------------------------
# input / output
# --------------------------------------------------------------------------


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_file(path: Path, max_events: int):
    t, cycles, data, ids, version, stop = load_block(path, 0, max_events)
    return t, cycles, data, ids, version, stop


def run_sample(name: str, path: Path, max_events: int, cfg: dict):
    t, cycles, data, ids, version, stop = _read_file(path, max_events)
    rows, candidates = [], []
    for i in range(stop):
        ev = Event(i, data, i)
        mc = build_mc_record(data, i)
        row, diag = analyse_event(ev, mc, cfg)
        row["sample"] = name
        row["input_file"] = path.name
        rows.append(row)
        for rank, c in enumerate(diag["tags"]):
            candidates.append({
                "sample": name, "input_file": path.name,
                "event_entry": i, "candidate_rank": rank,
                "mode": c["mode"], "mass": _round(c["mass"]),
                "e": _round(c["p4"][0]), "px": _round(c["p4"][1]),
                "py": _round(c["p4"][2]), "pz": _round(c["p4"][3]),
                "track_indices": ";".join(str(x) for x in c["track_indices"]),
                "photon_indices": ";".join(str(x) for x in c["photon_indices"]),
                "pt": _round(pt_of(c["p4"])),
                "meson_mass": _round(c["meson_mass"]),
                "meson_dm": _round(c["meson_dm"])
                if c.get("meson_dm") is not None else "",
                "extra_mass": _round(c["extra_mass"])
                if c.get("extra_mass") is not None else "",
                "n_tracks": len(c["track_indices"]),
                "n_photons": len(c["photon_indices"]),
                "truth_n_daughters": c["truth_n_daughters"],
                "truth_n_unassociated": c["truth_n_unassociated"],
                "truth_n_b_ancestors": c["truth_n_b_ancestors"],
                "truth_same_b": c["truth_same_b"],
                "truth_b_pdg": c["truth_b_pdg"]
                if c["truth_b_pdg"] is not None else "",
                "truth_matched_tag": c["truth_matched_tag"],
            })
    return {
        "name": name, "path": str(path), "entries": t.num_entries,
        "processed": stop, "cycles": cycles, "ids": ids,
        "podio_version": version, "rows": rows, "candidates": candidates,
    }


def _stats(values):
    x = np.asarray([v for v in values if v is not None and math.isfinite(v)],
                   dtype=float)
    if not len(x):
        return {"n": 0}
    q16, q50, q84 = np.percentile(x, [16, 50, 84])
    return {
        "n": int(len(x)),
        "mean": float(np.mean(x)), "std": float(np.std(x, ddof=1))
        if len(x) > 1 else 0.0,
        "median": float(q50), "q16": float(q16), "q84": float(q84),
        "iqr68": float(q84 - q16), "min": float(np.min(x)),
        "max": float(np.max(x)),
    }


def summarise(sample):
    rows = sample["rows"]
    c = sample["candidates"]
    n = len(rows)
    n_bminus = sum(r["has_bminus"] for r in rows)
    n_tagged = sum(r["tagged"] for r in rows)
    n_tagged_bminus = sum(r["tagged"] and r["has_bminus"] for r in rows)
    n_truth_tag = sum(r["tag_truth_matched"] for r in rows)
    n_truth_tag_bminus = sum(
        r["tag_truth_matched"] and r["has_bminus"] for r in rows
    )
    n_cand = len(c)
    n_truth_cand = sum(x["truth_matched_tag"] for x in c)
    # per-mode candidate and truth-matched counts
    modes = sorted({x["mode"] for x in c})
    per_mode = {}
    for m in modes:
        sub = [x for x in c if x["mode"] == m]
        per_mode[m] = {
            "candidates": len(sub),
            "truth_matched_candidates": sum(x["truth_matched_tag"] for x in sub),
            "purity": (sum(x["truth_matched_tag"] for x in sub) / len(sub))
            if sub else None,
        }
    # event-level tag denominator is events with a true B-.
    denom = n_bminus if n_bminus else 0
    eff_any = n_tagged_bminus / denom if denom else None
    eff_truth = n_truth_tag_bminus / denom if denom else None
    purity = n_truth_cand / n_cand if n_cand else None
    fakes = max(0, n_tagged - n_truth_tag)
    missing_mass = [r["m_miss"] for r in rows]
    e_res = [r["e_miss_minus_true"] for r in rows]
    p_res = [r["p_miss_minus_true"] for r in rows]
    tag_dm = [r["tag_dm"] for r in rows if r["tag_dm"] != ""]
    tag_dp = [r["tag_dp"] for r in rows if r["tag_dp"] != ""]
    return {
        "n_events": n,
        "n_events_with_bminus": n_bminus,
        "bminus_fraction": n_bminus / n if n else None,
        "n_events_tagged": n_tagged,
        "n_events_tagged_with_bminus": n_tagged_bminus,
        "n_events_truth_tagged": n_truth_tag,
        "n_events_truth_tagged_with_bminus": n_truth_tag_bminus,
        "tag_fraction_all_events": n_tagged / n if n else None,
        "tag_fraction_per_bminus": eff_any,
        "truth_tag_fraction_per_bminus": eff_truth,
        "n_candidates": n_cand,
        "n_truth_matched_candidates": n_truth_cand,
        "candidate_purity": purity,
        "truth_tag_efficiency_wilson68": wilson_interval(
            n_truth_tag_bminus, denom, 1.0) if denom else None,
        "truth_tag_efficiency_wilson95": wilson_interval(
            n_truth_tag_bminus, denom, 1.959963984540054) if denom else None,
        "candidate_purity_wilson95": wilson_interval(
            n_truth_cand, n_cand, 1.959963984540054) if n_cand else None,
        "n_fake_tag_events": fakes,
        "fake_fraction_of_tagged": fakes / n_tagged if n_tagged else None,
        "per_mode": per_mode,
        "m_miss": _stats(missing_mass),
        "m_miss_true": _stats([r["true_m_miss"] for r in rows]),
        "e_miss_minus_true": _stats(e_res),
        "p_miss_minus_true": _stats(p_res),
        "tag_mass_minus_true_B": _stats(tag_dm),
        "tag_momentum_minus_true_B": _stats(tag_dp),
    }


def write_csv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def make_plots(sample, out: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out.mkdir(parents=True, exist_ok=True)
    rows = sample["rows"]
    c = sample["candidates"]

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for label, keys, color in (
        ("truth-matched", [x["mass"] for x in c if x["truth_matched_tag"]], "C0"),
        ("fake", [x["mass"] for x in c if not x["truth_matched_tag"]], "C1"),
    ):
        if keys:
            ax[0].hist(keys, bins=40, histtype="step", label=label, color=color)
    ax[0].axvline(M_B_MINUS, color="k", ls="--", lw=1)
    ax[0].set_xlabel(r"$m_{\rm tag}$ [GeV]")
    ax[0].set_ylabel("candidates")
    ax[0].legend(fontsize=8)

    mm = [r["m_miss"] for r in rows]
    ax[1].hist(mm, bins=40)
    ax[1].set_xlabel(r"$m_{\rm miss}$ [GeV]")
    ax[1].set_ylabel("events")
    fig.tight_layout()
    fig.savefig(out / f"{sample['name']}_tag_mass_missing_mass.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    de = [r["e_miss_minus_true"] for r in rows]
    dp = [r["p_miss_minus_true"] for r in rows]
    ax[0].hist(de, bins=40)
    ax[0].axvline(0, color="k", ls="--", lw=1)
    ax[0].set_xlabel(r"$E_{\rm miss}-E_{\nu}^{\rm true}$ [GeV]")
    ax[0].set_ylabel("events")
    ax[1].hist(dp, bins=40)
    ax[1].axvline(0, color="k", ls="--", lw=1)
    ax[1].set_xlabel(r"$|\vec p_{\rm miss}-\vec p_{\nu}^{\rm true}|$ [GeV]")
    ax[1].set_ylabel("events")
    fig.tight_layout()
    fig.savefig(out / f"{sample['name']}_missing_closure.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 4))
    vals = [r["tag_dm"] for r in rows if r["tag_dm"] != ""]
    if vals:
        ax.hist(vals, bins=30)
    ax.axvline(0, color="k", ls="--", lw=1)
    ax.set_xlabel(r"$m_{\rm tag}-m_{B^-}^{\rm true}$ [GeV]")
    ax.set_ylabel("truth-matched events")
    fig.tight_layout()
    fig.savefig(out / f"{sample['name']}_tag_mass_resolution.png", dpi=140)
    plt.close(fig)


def manifest(samples, args):
    try:
        rev = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short",
                              "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
    except Exception:
        rev = None
    return {
        "study": "bplus_lnugamma_fei_tag_pilot_1k",
        "created_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(),
        "git_revision": rev,
        "code": str(Path(__file__).relative_to(REPO)),
        "code_sha256": sha256(Path(__file__)),
        "config": {
            "M_D0": M_D0, "M_DSTAR0": M_DSTAR0, "M_B_MINUS": M_B_MINUS,
            "M_K": M_K, "M_PI": M_PI, "M_PI0": M_PI0, "M_RHO": M_RHO,
            "photons_min_e": PHOTON_MIN_E, "track_min_pt": TRACK_MIN_PT,
            "d0_window": D0_WINDOW, "pi0_window": PI0_WINDOW,
            "dstar_diff_window": DSTAR_DIFF_WINDOW,
            "rho_window": RHO_WINDOW, "b_window": B_WINDOW,
            "max_d0": MAX_D0, "max_pi0": MAX_PI0,
            "max_dstar": MAX_DSTAR, "max_rho": MAX_RHO,
            "max_tag": MAX_TAG,
            "truth_blind_candidate_building": True,
        },
        "samples": {
            s["name"]: {
                "path": s["path"], "sha256": sha256(Path(s["path"])),
                "entries": s["entries"], "processed": s["processed"],
                "collection_ids": s["ids"],
                "podio_version": s["podio_version"],
            } for s in samples
        },
        "command": " ".join(sys.argv),
        "note": (
            "Pilot only: cut-based FEI-like candidate graph, no hadron PID, "
            "no vertex fit, no BDT. Truth is attached after candidates. "
            "Signal is forced B+ -> l nu gamma; the opposite b hadron is not "
            "forced to be B-."
        ),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--signal", nargs="+", default=[str(x) for x in DEFAULT_SIGNAL])
    ap.add_argument("--signal-names", nargs="+", default=["e", "mu"])
    ap.add_argument("--zbb", default=DEFAULT_ZBB)
    ap.add_argument("--max-events", type=int, default=1000,
                    help="events per input file")
    ap.add_argument("--out-dir", default=str(
        REPO / "outputs/studies/bplus_lnugamma/fei_tag_pilot_1k"))
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args(argv)
    if args.max_events <= 0:
        ap.error("--max-events must be positive")
    if len(args.signal) != len(args.signal_names):
        ap.error("--signal and --signal-names must have the same length")

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cfg = {
        "photons_min_e": PHOTON_MIN_E, "track_min_pt": TRACK_MIN_PT,
    }
    samples = []
    for name, path in zip(args.signal_names, args.signal):
        print(f"[signal {name}] {path}", flush=True)
        samples.append(run_sample(f"signal_{name}", Path(path),
                                  args.max_events, cfg))
    print(f"[zbb] {args.zbb}", flush=True)
    samples.append(run_sample("zbb", Path(args.zbb), args.max_events, cfg))

    for s in samples:
        write_csv(out / f"{s['name']}_events.csv", s["rows"],
                  list(s["rows"][0].keys()) if s["rows"] else [])
        write_csv(out / f"{s['name']}_tag_candidates.csv", s["candidates"],
                  list(s["candidates"][0].keys()) if s["candidates"] else [])
        if not args.no_plots:
            make_plots(s, out / "plots")

    summary = {s["name"]: summarise(s) for s in samples}
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    (out / "manifest.json").write_text(json.dumps(manifest(samples, args), indent=2))
    print(json.dumps({k: {
        "n_events": v["n_events"],
        "n_events_with_bminus": v["n_events_with_bminus"],
        "tag_fraction_all_events": v["tag_fraction_all_events"],
        "tag_fraction_per_bminus": v["tag_fraction_per_bminus"],
        "truth_tag_fraction_per_bminus": v["truth_tag_fraction_per_bminus"],
        "n_events_truth_tagged_with_bminus": v["n_events_truth_tagged_with_bminus"],
        "candidate_purity": v["candidate_purity"],
        "m_miss_median": v["m_miss"].get("median"),
        "tag_mass_iqr68": v["tag_mass_minus_true_B"].get("iqr68"),
    } for k, v in summary.items()}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
