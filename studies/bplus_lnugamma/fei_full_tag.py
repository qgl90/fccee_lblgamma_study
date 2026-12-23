#!/usr/bin/env python3
"""Full exclusive FEI-like hadronic tag on the opposite B.

This extends the 1k ``fei_tag_pilot`` graph with the dominant additional B-
modes:

  D0 -> K pi, K pi pi0, K pi pi pi, pi pi pi pi (mass hypotheses)
  D*0 -> D0 gamma/pi0
  a1- -> pi- pi+ pi-
  K*- -> K- pi0
  B- -> D0/D*0 + pi-, rho-, a1-, K-, K*-

Candidate building is truth blind.  Truth is attached afterwards and is used
only for efficiency, purity, completeness and closure labels.  A truth tag is
called *complete* only when the candidate contains every reconstructed
particle associated to the true B-; a same-ancestor tag that misses a
reconstructed daughter is explicitly not complete.

The missing-mass closure uses the true signal l+ and photon from the B+ and
the true neutrino as reference.  It therefore isolates the tag response; it
is not an analysis selection.

Usage:
  python3 studies/bplus_lnugamma/fei_full_tag.py --max-events 10000 \
      --out-dir outputs/studies/bplus_lnugamma/fei_full_tag_10k
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
REPO = _HERE.parents[1]
sys.path.insert(0, str(_HERE))

from central_loose import Event, build_mc_record, load_block  # noqa: E402
from fei_tag_pilot import (  # noqa: E402
    D0_WINDOW, M_B_MINUS, M_D0, M_PI, M_PI0, SQRT_S_Z,
    _assoc_map, _photon, _track, build_d0s, build_dstars, build_pi0s,
    p4_from_momentum,
    build_rhos, label_candidate, mass_of, p4_add, p4_of, pt_of,
    truth_b_for_rp,
)

M_K = 0.493677
A1_WINDOW = (0.9, 1.6)
KSTAR_WINDOW = (0.75, 1.05)
D0_4_WINDOW = 0.080
MAX_A1 = 80
MAX_KSTAR = 80
MAX_D0_4 = 40
MAX_D0_PI0 = 80
MAX_TAG_FULL = 160


def _key_indices(*parts):
    out = []
    for p in parts:
        out.extend(p)
    return tuple(sorted(set(int(x) for x in out)))


def build_d0s_fourbody(tracks):
    """D0 -> K pi pi pi and pi pi pi pi mass combinations, no PID."""
    out, seen = [], set()
    n = len(tracks)
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                for d in range(c + 1, n):
                    ts = (tracks[a], tracks[b], tracks[c], tracks[d])
                    if sum(t["charge"] for t in ts) != 0:
                        continue
                    key = tuple(sorted(t["index"] for t in ts))
                    if key in seen:
                        continue
                    seen.add(key)
                    p = (0.0, 0.0, 0.0, 0.0)
                    for t in ts:
                        p = p4_add(p, t["p"])
                    m = mass_of(p)
                    if abs(m - M_D0) > D0_4_WINDOW or pt_of(p) < 0.7:
                        continue
                    out.append({
                        "p4": p, "mass": m, "assignment": "4body",
                        "track_indices": list(key), "charge": 0,
                    })
    out.sort(key=lambda x: abs(x["mass"] - M_D0))
    return out[:MAX_D0_4]


def build_d0s_pi0(tracks, pi0s):
    """D0 -> K pi pi0, with the charged pair at the K-pi mass (not at m_D0)."""
    out, seen = [], set()
    for pi0 in pi0s:
        for a in range(len(tracks)):
            for b in range(a + 1, len(tracks)):
                t1, t2 = tracks[a], tracks[b]
                if t1["charge"] == t2["charge"]:
                    continue
                key = (tuple(sorted((t1["index"], t2["index"]))),
                       tuple(sorted(pi0["photon_indices"])))
                if key in seen:
                    continue
                best = None
                for m1, m2, assignment in (
                        (M_K, M_PI, "Kpi"), (M_PI, M_K, "piK"),
                        (M_K, M_K, "KK"), (M_PI, M_PI, "pipi")):
                    q1 = p4_from_momentum(t1["px"], t1["py"], t1["pz"], m1)
                    q2 = p4_from_momentum(t2["px"], t2["py"], t2["pz"], m2)
                    p = p4_add(p4_add(q1, q2), pi0["p4"])
                    m = mass_of(p)
                    if best is None or abs(m - M_D0) < abs(best[0] - M_D0):
                        best = (m, assignment, p)
                m, assignment, p = best
                if abs(m - M_D0) > D0_WINDOW or pt_of(p) < 0.7:
                    continue
                seen.add(key)
                out.append({
                    "p4": p, "mass": m, "assignment": assignment + "+pi0",
                    "track_indices": [t1["index"], t2["index"]],
                    "photon_indices": list(pi0["photon_indices"]),
                    "charge": 0,
                })
    out.sort(key=lambda x: abs(x["mass"] - M_D0))
    return out[:MAX_D0_PI0]


def build_a1s(tracks):
    """a1- -> pi- pi+ pi-, all pion mass hypotheses."""
    out, seen = [], set()
    for a in range(len(tracks)):
        for b in range(a + 1, len(tracks)):
            for c in range(b + 1, len(tracks)):
                ts = (tracks[a], tracks[b], tracks[c])
                if sum(t["charge"] for t in ts) != -1:
                    continue
                key = tuple(sorted(t["index"] for t in ts))
                if key in seen:
                    continue
                seen.add(key)
                p = p4_add(p4_add(ts[0]["p"], ts[1]["p"]), ts[2]["p"])
                m = mass_of(p)
                if not (A1_WINDOW[0] <= m <= A1_WINDOW[1]) or pt_of(p) < 0.2:
                    continue
                out.append({
                    "p4": p, "mass": m, "assignment": "3pi",
                    "track_indices": list(key), "charge": -1,
                })
    out.sort(key=lambda x: abs(x["mass"] - 1.23))
    return out[:MAX_A1]


def build_kstars(tracks, pi0s):
    """K*- -> K- pi0; K/pi mass assignment is not selected (no PID)."""
    out, seen = [], set()
    for t in tracks:
        if t["charge"] != -1:
            continue
        for pi0 in pi0s:
            p = p4_add(t["p"], pi0["p4"])
            m = mass_of(p)
            if not (KSTAR_WINDOW[0] <= m <= KSTAR_WINDOW[1]):
                continue
            key = (t["index"], tuple(pi0["photon_indices"]))
            if key in seen:
                continue
            seen.add(key)
            out.append({
                "p4": p, "mass": m, "track_indices": [t["index"]],
                "photon_indices": list(pi0["photon_indices"]),
                "charge": -1,
            })
    out.sort(key=lambda x: abs(x["mass"] - 0.892))
    return out[:MAX_KSTAR]


def build_full_tags(d0s, dstars, pions, rhos, a1s, kstars):
    """B- -> D0/D*0 + pi/rho/a1/K/K* exclusive candidates."""
    out, seen = [], set()

    def add(mode, parent, extra, p4):
        m = mass_of(p4)
        if abs(m - M_B_MINUS) > 0.30:
            return
        tracks = list(parent["track_indices"]) + list(extra["track_indices"])
        photons = list(parent.get("photon_indices", [])) + \
            list(extra.get("photon_indices", []))
        key = (mode, tuple(sorted(set(tracks))), tuple(sorted(set(photons))))
        if key in seen:
            return
        seen.add(key)
        out.append({
            "mode": mode, "p4": p4, "mass": m, "charge": -1,
            "track_indices": sorted(set(tracks)),
            "photon_indices": sorted(set(photons)),
            "meson_mass": parent["mass"],
            "meson_dm": parent.get("dm"),
            "extra_mass": extra.get("mass"),
        })

    for d0 in d0s:
        for pi in pions:
            if pi["charge"] == -1:
                add("D0pi", d0, pi, p4_add(d0["p4"], p4_of(pi)))
        for rho in rhos:
            add("D0rho", d0, rho, p4_add(d0["p4"], rho["p4"]))
        for a1 in a1s:
            add("D0a1", d0, a1, p4_add(d0["p4"], a1["p4"]))
        for k in kstars:
            add("D0Kstar", d0, k, p4_add(d0["p4"], k["p4"]))
        # A charged track as K-; the same hypothesis as D0pi but retained as a
        # named mode because it is a distinct physical decay.
        for k in pions:
            if k["charge"] == -1:
                add("D0K", d0, k, p4_add(d0["p4"], p4_of(k)))

    for ds in dstars:
        for pi in pions:
            if pi["charge"] == -1:
                add("Dst0pi", ds, pi, p4_add(ds["p4"], p4_of(pi)))
        for rho in rhos:
            add("Dst0rho", ds, rho, p4_add(ds["p4"], rho["p4"]))
        for a1 in a1s:
            add("Dst0a1", ds, a1, p4_add(ds["p4"], a1["p4"]))
        for k in kstars:
            add("Dst0Kstar", ds, k, p4_add(ds["p4"], k["p4"]))
        for k in pions:
            if k["charge"] == -1:
                add("Dst0K", ds, k, p4_add(ds["p4"], p4_of(k)))

    out.sort(key=lambda x: (abs(x["mass"] - M_B_MINUS), x["mode"]))
    return out[:MAX_TAG_FULL]


def descendants(mc, root):
    children = defaultdict(list)
    for k, parents in enumerate(mc.parents):
        for p in parents:
            children[p].append(k)
    stack = list(children[root])
    seen = set()
    while stack:
        k = stack.pop()
        if k in seen:
            continue
        seen.add(k)
        stack.extend(children[k])
    return seen


def event_truth(mc, ev, assoc):
    bs = [k for k, pdg in enumerate(mc.pdg) if int(pdg) == -521]
    bps = [k for k, pdg in enumerate(mc.pdg) if int(pdg) == 521]
    b = bs[0] if bs else None
    b_rps = set()
    if b is not None:
        for r in range(len(ev.typ)):
            if truth_b_for_rp(ev, mc, assoc, r)[0] == b:
                b_rps.add(r)
    final = [] if b is None else [k for k in descendants(mc, b) if int(mc.status[k]) == 1]
    hadronic = bool(final) and not any(
        abs(int(mc.pdg[k])) in (11, 13, 15, 12, 14, 16) for k in final)
    signal = None
    if bps:
        bp = bps[0]
        fp = [k for k in descendants(mc, bp) if int(mc.status[k]) == 1]
        lept = [k for k in fp if abs(int(mc.pdg[k])) in (11, 13)]
        gams = [k for k in fp if int(mc.pdg[k]) == 22]
        nus = [k for k in fp if abs(int(mc.pdg[k])) in (12, 14, 16)]
        if lept and gams:
            signal = {
                "lepton": np.asarray(mc.four_vector(lept[0])),
                "photon": np.asarray(mc.four_vector(gams[0])),
                "neutrino": (np.asarray(mc.four_vector(nus[0]))
                             if nus else np.zeros(4)),
            }
    return {"b_index": b, "b_rps": b_rps, "hadronic": hadronic,
            "has_bminus": int(b is not None), "signal": signal}


def label_complete(c, b_rps):
    rps = set(c["track_indices"]) | set(c["photon_indices"])
    c["truth_complete_b"] = int(
        c["truth_matched_tag"] == 1 and b_rps and rps == b_rps)
    return c


def analyse(ev, mc):
    tracks = [x for x in (_track(ev, i) for i in range(len(ev.typ))) if x]
    photons = [x for x in (_photon(ev, i) for i in range(len(ev.typ))) if x]
    pi0s = build_pi0s(photons)
    d0s = build_d0s(tracks, pi0s) + build_d0s_pi0(tracks, pi0s) + build_d0s_fourbody(tracks)
    dstars = build_dstars(d0s, photons, pi0s)
    rhos = build_rhos(tracks, pi0s)
    a1s = build_a1s(tracks)
    kstars = build_kstars(tracks, pi0s)
    pions = [t for t in tracks if t["charge"] == -1]
    tags = build_full_tags(d0s, dstars, pions, rhos, a1s, kstars)
    assoc = _assoc_map(ev)
    for c in tags:
        label_candidate(ev, mc, assoc, c)
    truth = event_truth(mc, ev, assoc)
    for c in tags:
        label_complete(c, truth["b_rps"])
    complete = [c for c in tags if c["truth_complete_b"] == 1]
    best_complete = min(complete, key=lambda c: abs(c["mass"] - M_B_MINUS)) \
        if complete else None
    best = tags[0] if tags else None
    row = {
        "event_entry": ev.entry,
        "n_tag": len(tags), "n_complete": len(complete),
        "has_bminus": truth["has_bminus"],
        "hadronic_bminus": int(truth["hadronic"]),
        "best_complete": int(best_complete is not None),
        "best_mode": best["mode"] if best else "",
        "best_mass": best["mass"] if best else "",
        "best_complete_mode": best_complete["mode"] if best_complete else "",
        "tag_mass": best_complete["mass"] if best_complete else "",
        "tag_dm": "", "tag_dp": "",
        "m_miss": "", "m_miss_true_nu": "", "p_miss_nu": "",
    }
    if best_complete is not None and truth["b_index"] is not None:
        b = truth["b_index"]
        row["tag_dm"] = best_complete["mass"] - float(mc.mass[b])
        row["tag_dp"] = math.sqrt(sum(
            (best_complete["p4"][j] - mc.four_vector(b)[j]) ** 2
            for j in (1, 2, 3)))
        if truth["signal"] is not None:
            pz = np.asarray((SQRT_S_Z, 0.0, 0.0, 0.0))
            ptag = np.asarray(best_complete["p4"])
            pm = pz - ptag - truth["signal"]["lepton"] - truth["signal"]["photon"]
            m2 = float(pm[0] ** 2 - np.dot(pm[1:], pm[1:]))
            row["m_miss"] = math.sqrt(max(m2, 0.0))
            nu = truth["signal"]["neutrino"]
            row["p_miss_nu"] = float(np.linalg.norm(pm[1:] - nu[1:]))
    return row


def _stats(vals):
    x = np.asarray([v for v in vals if v not in ("", None) and math.isfinite(float(v))],
                   dtype=float)
    if not len(x):
        return {"n": 0}
    lo, med, hi = np.percentile(x, [16, 50, 84])
    return {"n": int(len(x)), "median": float(med), "q16": float(lo),
            "q84": float(hi), "half68": float((hi - lo) / 2),
            "mean": float(np.mean(x)), "std": float(np.std(x, ddof=1)) if len(x) > 1 else 0.0}


def run_sample(name, path, max_events):
    t, cycles, data, ids, version, stop = load_block(path, 0, max_events)
    rows = []
    for i in range(stop):
        ev = Event(i, data, i)
        mc = build_mc_record(data, i)
        rows.append(analyse(ev, mc))
    h = [r for r in rows if r["hadronic_bminus"]]
    complete = [r for r in h if r["best_complete"]]
    allb = [r for r in rows if r["has_bminus"]]
    return {
        "name": name, "path": str(path), "processed": stop, "cycles": cycles,
        "ids": ids, "podio_version": version,
        "summary": {
            "events": stop, "has_bminus": len(allb), "hadronic_bminus": len(h),
            "complete_events": len(complete),
            "complete_per_hadronic": len(complete) / len(h) if h else None,
            "complete_per_all_b": len(complete) / len(allb) if allb else None,
            "tag_mass": _stats([r["tag_mass"] for r in complete]),
            "tag_dm": _stats([r["tag_dm"] for r in complete]),
            "tag_dp": _stats([r["tag_dp"] for r in complete]),
            "m_miss": _stats([r["m_miss"] for r in complete]),
            "p_miss_nu": _stats([r["p_miss_nu"] for r in complete]),
            "per_mode": dict(sorted(
                ((m, sum(1 for c in rows for _ in [0] if c["best_complete"] and c["best_complete_mode"] == m))
                 for m in {r["best_complete_mode"] for r in complete}), key=lambda x: -x[1])),
        },
        "rows": rows,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-events", type=int, default=10000)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=["zbb"])
    args = ap.parse_args()
    manifest = json.loads((Path("outputs/studies/bplus_lnugamma/fei_tag_pilot_tagstat_10k/manifest.json")).read_text())
    names = {
        "zbb": "zbb",
        "signal_e": "signal_bplus2enugamma_tagstat",
        "signal_mu": "signal_bplus2munugamma_tagstat",
    }
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for name in args.samples:
        key = names[name]
        p = Path(manifest["samples"][key]["path"])
        s = run_sample(name, p, args.max_events)
        results[name] = s["summary"]
        with (out / f"{name}_events.csv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(s["rows"][0]))
            w.writeheader(); w.writerows(s["rows"])
        print(name, json.dumps(s["summary"], indent=2), flush=True)
    (out / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
