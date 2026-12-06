#!/usr/bin/env python3
"""B -> gamma gamma: Zbb candidates passing the BDT, split by the photon origin per calorimeter design
(PI 2026-12-05: the main Zbb background is pi0 that the calorimeter cannot resolve).

Survivors per design: nominal Delphes BDT score > --cut (the score uses the Delphes photons; only the
mass is design-dependent here) and the emulated gg_mass_calo_<design> inside --window. Inputs: the
unfiltered training slice (zbb_v5_mva_gg, score computed, test-split events only) and the soft-cut files
(zbb_v5_bdt_gg, stored score, independent of training).

For each candidate photon the MC photon(s) linked to the reco neutral are read back from the central
EDM4hep event. If the leading one comes from a pi0 or eta, its sibling photon is classified per design
with the rules of calo_emulation.h:
  merged      sibling in the same eta-phi tower (tower mode) or impact within merge_size mm (distance mode)
  lost        sibling below the design threshold (true energy) -> single-photon fake, no veto possible
  resolved    sibling reconstructed separately above threshold -> removable by a pi0/eta veto
Other photons: "direct" (parent is not pi0/eta: b hadron, B*, FSR, ...) or "no MC photon".
Candidate class: "resolved (vetoable)" if any photon is resolved; else "merged" if any is merged;
else "lost partner" if any is lost; else "direct photons". Closure: for photon 1 the offline
"merged" decision is compared with the stored gg_gamma_nmerged_calo_<design> >= 2.

2026-12-06: the central entry is now found with entry_map (event_entry = rdfentry_ is not the input
entry in the multithreaded Condor jobs). docs/data/gg_design_breakdown_cut0p4_20261206.json was made
before this fix and is superseded by gg_pi0_records.py + gg_pi0_followups.py.

Usage: myenv/run python studies/mva/gg_design_breakdown.py --model-dir <gg model> --cut 0.4 --out <json>
"""
import argparse
import collections
import glob
import json
import math
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import entry_map  # noqa: E402
import train_mode_bdt as tm  # noqa: E402

XRD = "root://eoslhcb.cern.ch/"
DESIGNS = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
KR, KZ = 2250.0, 2500.0


def impact(p, v):
    e = math.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
    u = [x / e for x in p]
    a = u[0] ** 2 + u[1] ** 2; b = 2 * (v[0] * u[0] + v[1] * u[1]); c = v[0] ** 2 + v[1] ** 2 - KR ** 2
    t = (-b + math.sqrt(max(b * b - 4 * a * c, 0))) / (2 * a) if a > 1e-12 else 1e12
    if abs(v[2] + t * u[2]) > KZ:
        t = ((KZ if u[2] > 0 else -KZ) - v[2]) / u[2]
    return [v[i] + t * u[i] for i in range(3)]


def merged(p1, v1, p2, v2, d):
    if d["merge_mode"] == "tower":
        s = d["merge_size"]
        def b(p):
            pt = math.hypot(p[0], p[1])
            return (math.floor(math.asinh(p[2] / pt) / s), math.floor(math.atan2(p[1], p[0]) / s))
        return b(p1) == b(p2)
    x1, x2 = impact(p1, v1), impact(p2, v2)
    return math.dist(x1, x2) < d["merge_size"]


class Event:
    B = {"pdg": "Particle.PDG", "pb": "Particle.parents_begin", "pe": "Particle.parents_end",
         "db": "Particle.daughters_begin", "de": "Particle.daughters_end",
         "px": "Particle.momentum.x", "py": "Particle.momentum.y", "pz": "Particle.momentum.z",
         "vx": "Particle.vertex.x", "vy": "Particle.vertex.y", "vz": "Particle.vertex.z"}

    def __init__(self, tree, entry):
        cols = {k: f"Particle/{v}" for k, v in self.B.items()}
        cols.update({"par": "Particle#0/Particle#0.index", "dau": "Particle#1/Particle#1.index",
                     "arec": "MCRecoAssociations#0/MCRecoAssociations#0.index",
                     "asim": "MCRecoAssociations#1/MCRecoAssociations#1.index"})
        a = tree.arrays(list(cols.values()), entry_start=entry, entry_stop=entry + 1, how=dict)
        self.d = {k: ak.to_list(a[v][0]) for k, v in cols.items()}
        self.mc_of = collections.defaultdict(list)
        for r, s in zip(self.d["arec"], self.d["asim"]):
            self.mc_of[r].append(s)

    def p(self, m):
        return [self.d["px"][m], self.d["py"][m], self.d["pz"][m]]

    def v(self, m):
        return [self.d["vx"][m], self.d["vy"][m], self.d["vz"][m]]

    def e(self, m):
        return math.sqrt(sum(x * x for x in self.p(m)))


def classify_photon(ev, reco, designs):
    links = [m for m in ev.mc_of.get(int(reco), []) if ev.d["pdg"][m] == 22]
    if not links:
        return {d["name"]: "no MC photon" for d in designs}, None
    seed = max(links, key=ev.e)
    par = ev.d["par"][ev.d["pb"][seed]:ev.d["pe"][seed]]
    ppdg = abs(ev.d["pdg"][par[0]]) if par else 0
    if ppdg not in (111, 221):
        return {d["name"]: "direct" for d in designs}, ppdg
    sibs = [k for k in ev.d["dau"][ev.d["db"][par[0]]:ev.d["de"][par[0]]] if k != seed and ev.d["pdg"][k] == 22]
    out = {}
    for d in designs:
        if not sibs:
            out[d["name"]] = "lost"; continue
        s = max(sibs, key=ev.e)
        if merged(ev.p(seed), ev.v(seed), ev.p(s), ev.v(s), d):
            out[d["name"]] = "merged"
        elif ev.e(s) < d["threshold_gev"]:
            out[d["name"]] = "lost"
        else:
            out[d["name"]] = "resolved"
    return out, ppdg


def cand_class(c1, c2):
    cs = (c1, c2)
    if "resolved" in cs:
        return "resolved (vetoable)"
    if "merged" in cs:
        return "merged"
    if "lost" in cs:
        return "lost partner"
    if "no MC photon" in cs:
        return "no MC photon"
    return "direct photons"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--cut", type=float, default=0.4)
    ap.add_argument("--window", type=float, nargs=2, default=(4.9, 5.7))
    ap.add_argument("--max-files", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import xgboost as xgb
    summ = json.loads((a.model_dir / "training_summary.json").read_text())
    feats = summ["features"]; bst = xgb.Booster(); bst.load_model(str(a.model_dir / "model.json"))
    cfg = {d["name"]: d for d in json.loads((REPO / "config/calo_designs_v1.json").read_text())["designs"]}
    designs = [cfg[n] for n in DESIGNS]
    ref = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    n_zbb = float(ref["N_Z"]["value"] if isinstance(ref["N_Z"], dict) else ref["N_Z"]) * \
        float(ref["B_Zbb"]["value"] if isinstance(ref["B_Zbb"], dict) else ref["B_Zbb"])
    counts = {d: collections.Counter() for d in DESIGNS}
    closure = {d: collections.Counter() for d in DESIGNS}
    parents = collections.Counter()
    eff_events, files_used = 0.0, collections.Counter()
    for study, slice_ in (("zbb_v5_mva_gg", True), ("zbb_v5_bdt_gg", False)):
        st_files = sorted(glob.glob(str(REPO / f"work/condor_tasks/{study}/stage1/status/zbb_chunk*.json")))
        for sf in st_files:
            st = json.load(open(sf))
            if st.get("state") != "done":
                continue
            if a.max_files and sum(files_used.values()) >= a.max_files:
                break
            out = st["staged"][0]; central = st["command"].split()[-1]
            f = uproot.open(XRD + out)
            evp = int(f["eventsProcessed"].member("fVal"))
            files_used[study] += 1
            eff_events += 0.25 * evp if slice_ else evp
            t = f["events"]
            if t.num_entries == 0:
                continue
            cols = ["event_entry", "gg_mass", "gg_photon1_index", "gg_photon2_index", "gg_photon1_energy", "reco_mc_index"] + \
                   [f"gg_mass_calo_{d}" for d in DESIGNS] + [f"gg_gamma_nmerged_calo_{d}" for d in DESIGNS]
            arr = t.arrays(cols + (feats if slice_ else ["gg_bdt_score"]))
            if slice_:
                n = ak.to_numpy(ak.num(arr.gg_mass))
                X = np.column_stack([ak.to_numpy(ak.flatten(arr[c])).astype(np.float32) for c in feats])
                X[~np.isfinite(X)] = -999.0
                score = ak.unflatten(bst.predict(xgb.DMatrix(X)), n)
                test = tm.split_code(["zbb"] * len(arr), [Path(out).name] * len(arr), ak.to_numpy(arr.event_entry)) == 2
            else:
                score = arr.gg_bdt_score
                test = np.ones(len(arr), bool)
            base = (score > a.cut) & test[:, None]
            anyd = None
            for d in DESIGNS:
                md = arr[f"gg_mass_calo_{d}"]
                sel = base & (md > a.window[0]) & (md < a.window[1])
                anyd = sel if anyd is None else (anyd | sel)
            rows = np.flatnonzero(ak.to_numpy(ak.any(anyd, axis=1)))
            if not len(rows):
                continue
            ct = uproot.open(central)["events"]
            ci = entry_map.CentralIndex(ct)
            for r in rows:
                c0 = int(np.flatnonzero(ak.to_numpy(base[r]))[0]); i1 = int(arr.gg_photon1_index[r][c0])
                j = ci.find(len(arr.reco_mc_index[r]), i1, arr.gg_photon1_energy[r][c0], arr.reco_mc_index[r][i1])
                if j < 0:
                    continue
                ev = Event(ct, j)
                for c in np.flatnonzero(ak.to_numpy(base[r])):
                    k1, p1 = classify_photon(ev, arr.gg_photon1_index[r][c], designs)
                    k2, p2 = classify_photon(ev, arr.gg_photon2_index[r][c], designs)
                    for pp in (p1, p2):
                        parents[str(pp)] += 1
                    for d in DESIGNS:
                        md = float(arr[f"gg_mass_calo_{d}"][r][c])
                        if not (a.window[0] < md < a.window[1]):
                            continue
                        counts[d][cand_class(k1[d], k2[d])] += 1
                        stored = int(arr[f"gg_gamma_nmerged_calo_{d}"][r][c]) >= 2
                        closure[d][(k1[d] == "merged", stored)] += 1
    scale = n_zbb / eff_events if eff_events else 0.0
    res = {"cut": a.cut, "window_gev": a.window, "files": dict(files_used), "effective_zbb_events": eff_events,
           "scale_to_N_Z_B_Zbb": scale, "photon_parent_abs_pdg": dict(parents.most_common(12)),
           "designs": {d: {"candidates": sum(counts[d].values()), "classes": dict(counts[d].most_common()),
                           "expected_zbb_candidates": {k: v * scale for k, v in counts[d].items()},
                           "closure_photon1_merged(offline,stored)": {str(k): v for k, v in closure[d].items()}}
                       for d in DESIGNS},
           "notes": "score from Delphes photons (nominal); mass per design from the emulation; slice events: test split only "
                    "(effective events = 0.25 x processed); classes from MC truth after selection, label only."}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(f"files {dict(files_used)}  effective Zbb events {eff_events:.3g}  scale {scale:.3g}")
    cls = ["merged", "lost partner", "resolved (vetoable)", "direct photons", "no MC photon"]
    print(f"{'design':14s}{'cands':>7s}" + "".join(f"{c[:14]:>16s}" for c in cls))
    for d in DESIGNS:
        print(f"{d:14s}{sum(counts[d].values()):7d}" + "".join(f"{counts[d].get(c, 0):16d}" for c in cls))
    print("closure photon1 merged (offline, stored):", {d: dict(closure[d]) for d in DESIGNS})


if __name__ == "__main__":
    main()
