#!/usr/bin/env python3
"""Which b hadron do the selected phi gamma background candidates come from, and can they fake a CP asymmetry?

Reads the candidates of apply_phigamma_bdt.py (frozen BDT), goes back to the central EDM4hep event of each one that passes
the 90% cut in the Bs window, and follows the two tracks and the photon up to their b hadron. A background can fake S or C
only if the b hadron is a Bs (the asymmetry must oscillate with dms) and its decay is not flavour specific: the selection does
not see the charge of the final state, so f and its conjugate are added and the cos(dms t) terms of flavour-specific decays cancel.

  python studies/phigamma/background_ancestry.py --zbb PART.npz [PART.npz ...] --out docs/data/bs2phigamma_background_ancestry.json

The candidate files store a 32-bit hash of the input file name; the file is found by hashing the names of the central sample.
Truth is read only after the selection.
"""
import argparse
import collections
import glob
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "studies/mva"), str(REPO / "studies/phigamma")]
CENTRAL = "/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zbb_ecm91/events_*.root"
PREFIXES = ("", "root://eospublic.cern.ch/", "root://eospublic.cern.ch//")
CUT_SET, CUT_KEY, CUT_EFF = "without + shape", "noDLshape", 0.9
MASK = (1 << 64) - 1
EXCITED = {433: 431, 435: 431, 10431: 431, 10433: 431, 20433: 431, 413: 411, 423: 421}   # D(s) excitations -> ground state
NEUTRAL = {22, 111, 221, 331, 113, 223, 333, 130, 310, 441, 443, 445, 100443, 10441, 20443}


def std_hash(text, seed=0xc70f6907):
    """std::hash<std::string> of libstdc++ on 64-bit machines (Murmur 64A)."""
    data, mul = text.encode(), 0xc6a4a7935bd1e995
    mix = lambda v: (v ^ (v >> 47)) & MASK  # noqa: E731
    h, cut = (seed ^ (len(data) * mul)) & MASK, len(data) & ~7
    for i in range(0, cut, 8):
        k = mix(int.from_bytes(data[i:i + 8], "little") * mul & MASK) * mul & MASK
        h = ((h ^ k) * mul) & MASK
    if len(data) & 7:
        h = ((h ^ int.from_bytes(data[cut:], "little")) * mul) & MASK
    return mix(mix(h) * mul & MASK)


def find_files(hashes, paths):
    """{hash: path}: the hash is that of '<file as given to the job>/events' (RSampleInfo::AsString), low 32 bits."""
    want, out = set(hashes), {}
    for p in paths:
        for prefix in PREFIXES:
            h = std_hash(prefix + p + "/events") & 0xffffffff
            if h in want and out.setdefault(h, p) != p:
                raise ValueError(f"two input files share the hash {h}")
    return out


def ancestor(ev, parent):
    """Weakly decaying b hadron above a daughter whose MC parent has index `parent`; None if there is none."""
    from survivor_ancestry import is_b
    if parent < 0:
        return None
    if not is_b(ev.d["pdg"][parent]):
        return ev.b_ancestor(parent)
    b = parent
    while any(is_b(ev.d["pdg"][k]) for k in ev.kids(b)):
        b = next(k for k in ev.kids(b) if is_b(ev.d["pdg"][k]))
    return b


def decay_type(products):
    """'flavour specific', or the kind of Bs decay whose final state Bs and anti-Bs share. D(s)* count as D(s)."""
    p = [(1 if x > 0 else -1) * EXCITED.get(abs(x), abs(x)) for x in products]
    charm = [x for x in p if 400 < abs(x) < 440]
    if sorted(p) == sorted(x if abs(x) in NEUTRAL else -x for x in p):
        ccbar = any(abs(x) // 10 % 100 == 44 for x in p)
        return "charm pair" if charm else "charmonium" if ccbar else "charmless, self-conjugate"
    if len(charm) == 1 and abs(charm[0]) == 431 and sum(abs(x) in (321, 323) for x in p) == 1:
        return "Ds K"
    return "flavour specific"


def classify(ev, parents):
    """(origin, type of the Bs decay or '', decay) of one candidate; parents = MC parent index of track, track, photon."""
    from survivor_ancestry import name
    b = [ancestor(ev, p) for p in parents]
    flavour = lambda i: name(abs(ev.d["pdg"][i])) if i is not None else "no b hadron"  # noqa: E731
    if b[0] == b[1] == b[2]:
        origin = "all from one " + flavour(b[0]) if b[0] is not None else "no b hadron"
    elif b[0] == b[1]:
        origin = f"tracks from {flavour(b[0])}, photon from " + ("the other b" if None not in b else flavour(b[2]))
    else:
        origin = "tracks from different sources"
    bs = next((i for i in b if i is not None and abs(ev.d["pdg"][i]) == 531), None)
    if bs is None:
        return origin, "", ""
    products = [ev.d["pdg"][k] for k in ev.kids(bs)]
    return origin, decay_type(products), "Bs -> " + " ".join(sorted(name(x) for x in products))


def main():
    import uproot
    from bdt_survivors import label
    from survivor_ancestry import Event
    from train_phigamma_bdt import M_BS, WINDOW
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zbb", nargs="+", required=True)
    ap.add_argument("--central", default=CENTRAL, help="glob of the central input files")
    ap.add_argument("--bdt", type=Path, default=REPO / "docs/data/bs2phigamma_bdt_20261224.json")
    ap.add_argument("--max", type=int, default=0, help="stop after this many candidates (test)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    parts = [np.load(p) for p in a.zbb]
    z = {k: np.concatenate([p[k] for p in parts]) for k in parts[0].files if parts[0][k].ndim}
    cut = next(r["cut"] for r in json.loads(a.bdt.read_text())["results"][CUT_SET] if r["signal_eff"] == CUT_EFF)
    keep = np.flatnonzero(~z["true_event"] & (z["score_" + CUT_KEY] > np.take(cut, z["fold"])) & (np.abs(z["mass"] - M_BS) < WINDOW))
    keep = keep[np.argsort(z["event"][keep], kind="stable")][:a.max or None]
    file_hash, entry = z["event"][keep] // 1_000_000, z["event"][keep] % 1_000_000
    files = find_files(file_hash.tolist(), sorted(glob.glob(a.central)))
    lost = sum(int(h) not in files for h in file_hash)
    print(f"{len(keep)} candidates in {len(set(z['event'][keep].tolist()))} events; input file not found for {lost}")
    if lost:
        raise SystemExit("Input files not identified: check --central and PREFIXES against the study configuration.")
    counts, bs_types, bs_decays, by_label = (collections.Counter() for _ in range(4))
    records, tree, opened = [], None, None
    for i, h, e in zip(keep, file_hash, entry):
        if h != opened:
            tree, opened = uproot.open(files[int(h)])["events"], h
        ev = Event(tree, int(e))
        parents, pdgs = z["leg_parent_index"][i], z["leg_parent_pdg"][i]
        for p, q in zip(parents, pdgs):                      # guards against a wrong file or entry
            if p >= 0 and (p >= len(ev.d["pdg"]) or ev.d["pdg"][p] != q):
                raise SystemExit(f"truth mismatch in {files[int(h)]} entry {e}: stored parent {q} is not at index {p}")
        origin, kind, decay = classify(ev, [int(p) for p in parents])
        lab = label([(int(x), int(y), int(w)) for x, y, w in zip(z["leg_pdg"][i], pdgs, parents)])
        counts[origin] += 1
        by_label[f"{lab} | {origin}"] += 1
        if kind:
            bs_types[kind] += 1
            bs_decays[decay] += 1
        records.append({"event": int(z["event"][i]), "mass": float(z["mass"][i]), "kaon_id": int(z["pid_ok"][i]),
                        "label": lab, "origin": origin, "bs_decay_type": kind, "bs_decay": decay})
    shared = sum(v for k, v in bs_types.items() if k != "flavour specific")
    out = {"processed": sum(int(p["processed"]) for p in parts), "candidates": len(records), "origin": dict(counts.most_common()),
           "bs_decay_type": dict(bs_types.most_common()), "bs_decays": dict(bs_decays.most_common(40)),
           "label_and_origin": dict(by_label.most_common()), "records": records}
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("origin", "bs_decay_type")}, indent=1))
    for d, v in bs_decays.most_common(20):
        print(f"{v:5d}  {d}")
    print(f"Bs decays that can carry an asymmetry: {shared} of {len(records)} candidates")


if __name__ == "__main__":
    main()
