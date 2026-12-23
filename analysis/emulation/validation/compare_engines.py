"""Per-candidate v3 emulation against whole-event v4, through the full reconstruction of each decay chain.

  compare_engines.py REF_DIR NEW_DIR [--json OUT]

REF_DIR : run_chains.sh outputs with the v5 configs (Delphes candidates + v3 per-candidate masses)
NEW_DIR : <design>/<case>.root from run_chains.sh with V6=1 CALO_DESIGN=<design>
Same events in all files. For truth-matched candidates (one per event, the first): number of events, half width of the
central 68% of the B mass, bootstrap error. Photons above 2 GeV everywhere (mumu gamma is stored from 0.2 GeV).
For Z -> bb (cases *_zbb): number of candidates and of events with a candidate, all untruth-matched.
"""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

P = {"lb": ("lb", "lb_photon_energy"), "kst": ("bk", "bk_photon_energy"), "mumu": ("bs", "bs_photon_energy"),
     "gg": ("gg", "gg_photon2_energy")}
RNG = np.random.default_rng(20261223)


def half68(x):
    return 1e3 * float(np.subtract(*np.percentile(x, [84, 16])) / 2)


def read(path, prefix, energy, mass):
    t = uproot.open(path)["events"]
    a = t.arrays([mass, energy, f"{prefix}_truth_matched"])
    return a[mass], a[energy] > 2., a[f"{prefix}_truth_matched"] == 1


def signal(path, prefix, energy, mass=None):
    m, e, t = read(path, prefix, energy, mass or f"{prefix}_mass")
    m = m[(t if mass else t & e) & (m > 0)]
    m = ak.to_numpy(ak.flatten(m[:, :1]))
    boot = [half68(RNG.choice(m, len(m))) for _ in range(200)]
    return {"events": len(m), "median_gev": float(np.median(m)), "half68_mev": half68(m), "err_mev": float(np.std(boot))}


def background(path, prefix, energy):
    if uproot.open(path)["events"].num_entries == 0:  # nothing selected: ROOT writes no branches
        return {"candidates": 0, "events": 0}
    m, e, t = read(path, prefix, energy, f"{prefix}_mass")
    n = ak.to_numpy(ak.sum(e & ~t, axis=1))
    return {"candidates": int(n.sum()), "events": int((n > 0).sum())}


ap = argparse.ArgumentParser(); ap.add_argument("ref"); ap.add_argument("new"); ap.add_argument("--json")
a = ap.parse_args()
out = {}
for ref in sorted(Path(a.ref).glob("*.root")):
    chain, kind = ref.stem.rsplit("_", 1)
    if kind not in ("signal", "zbb"):
        continue
    prefix, energy = P[chain]
    row = out[ref.stem] = {"delphes": (signal if kind == "signal" else background)(ref, prefix, energy)}
    for new in sorted(Path(a.new).glob(f"*/{ref.stem}.root")):
        d = new.parent.name
        if kind == "signal":
            row[d] = {"v4": signal(new, prefix, energy)}
            mass = f"{prefix}_mass_calo_{d}"
            if mass in uproot.open(ref)["events"].keys(recursive=False):
                row[d]["v3"] = signal(ref, prefix, energy, mass)
        else:
            row[d] = {"v4": background(new, prefix, energy)}
    print(f"\n{ref.stem}: Delphes {row['delphes']}")
    for d, r in row.items():
        if d != "delphes":
            print(f"  {d:14s} " + "  |  ".join(f"{k} " + (f"{v['events']} events, {v['half68_mev']:.1f} +- {v['err_mev']:.1f} MeV"
                  if kind == "signal" else f"{v['candidates']} candidates in {v['events']} events") for k, v in r.items()))
if a.json:
    Path(a.json).write_text(json.dumps(out, indent=1) + "\n")
