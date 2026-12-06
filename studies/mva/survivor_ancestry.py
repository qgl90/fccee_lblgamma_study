#!/usr/bin/env python3
"""What survives the per-mode BDT in inclusive Zbb: MC ancestry of the surviving candidates (PI 2026-12-05:
find the exclusive backgrounds from the inclusive sample, then study them with their branching fractions).

For each Stage 1 file of a study, candidates with score > --cut inside --mass-window are kept. The score is
the stored <p>_bdt_score / v5_bdt_score of soft-cut files, or is computed with --model-dir (XGBoost) for the
unfiltered training slice. For each survivor the central EDM4hep input event (from the job status) is read
back (entry found with entry_map: event_entry = rdfentry_ is not the input entry in multithreaded
jobs; fixed 2026-12-06) and every candidate daughter is followed through MCRecoAssociations to its MC particle(s) and up to its
nearest b hadron. Truth is read only after the selection, as a label.

Per candidate it records: the daughters' MC PDG and parent PDG (photon: pi0/eta/b-hadron/other, and the number
of MC photons in the reco neutral = merged pi0/eta), the b-hadron ancestor of each daughter, and if all share
one b hadron its decay (direct daughters, and the stable final state with the used/missing particles).
Classes: "signal" (truth-matched), "same b hadron: <decay>", "two b hadrons", "b + non-b", "no b".

Usage:
  myenv/run python studies/mva/survivor_ancestry.py --mode gg --study zbb_v5_mva_gg --model-dir <dir> \
      --cut 0.9 --mass-window 4.9 5.7 --split test --out <json>
"""
import argparse
import collections
import glob
import json
import os
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies"
XRD = "root://eoslhcb.cern.ch/"
# photon daughter used to find the central entry (entry_map): (index column, energy column)
FINGERPRINT = {"mumu": ("bs_photon_index", "bs_photon_energy"), "kst": ("bk_photon_index", "bk_photon_energy"),
               "gg": ("gg_photon1_index", "gg_photon1_energy"), "lb": ("lb_photon_index", "lb_photon_energy")}
VETO = {"phi": (0.98, 1.06), "jpsi": (2.9, 3.2), "psi2s": (3.55, 3.80)}
SPEC = {"mumu": ("bs", ["bs_muplus_index", "bs_muminus_index", "bs_photon_index"]),
        "kst": ("bk", ["bk_kaon_index", "bk_pion_index", "bk_photon_index"]),
        "gg": ("gg", ["gg_photon1_index", "gg_photon2_index"]),
        "lb": ("lb", ["lb_proton_index", "lb_pion_index", "lb_photon_index"])}


def name(pdg):
    try:
        from particle import Particle
        return Particle.from_pdgid(int(pdg)).name
    except Exception:
        return str(int(pdg))


def is_b(pdg):
    a = abs(int(pdg))
    return (a // 100) % 10 == 5 or (a // 1000) % 10 == 5


def scores(arr, p, feats, booster):
    import xgboost as xgb
    n = ak.to_numpy(ak.num(arr[f"{p}_mass"]))
    X = np.column_stack([ak.to_numpy(ak.flatten(arr[f])).astype(np.float32) for f in feats])
    X[~np.isfinite(X)] = -999.0
    s = booster.predict(xgb.DMatrix(X)) if len(X) else np.zeros(0)
    return ak.unflatten(s, n)


class Event:
    def __init__(self, tree, entry):
        b = {"pdg": "Particle/Particle.PDG", "pb": "Particle/Particle.parents_begin", "pe": "Particle/Particle.parents_end",
             "db": "Particle/Particle.daughters_begin", "de": "Particle/Particle.daughters_end",
             "px": "Particle/Particle.momentum.x", "py": "Particle/Particle.momentum.y", "pz": "Particle/Particle.momentum.z",
             "par": "Particle#0/Particle#0.index", "dau": "Particle#1/Particle#1.index",
             "arec": "MCRecoAssociations#0/MCRecoAssociations#0.index", "asim": "MCRecoAssociations#1/MCRecoAssociations#1.index"}
        a = tree.arrays(list(b.values()), entry_start=entry, entry_stop=entry + 1, how=dict)
        self.d = {k: ak.to_list(a[v][0]) for k, v in b.items()}
        self.mc_of = collections.defaultdict(list)
        for r, s in zip(self.d["arec"], self.d["asim"]):
            self.mc_of[r].append(s)

    def parents(self, m):
        return self.d["par"][self.d["pb"][m]:self.d["pe"][m]]

    def kids(self, m):
        return self.d["dau"][self.d["db"][m]:self.d["de"][m]]

    def b_ancestor(self, m):
        seen, todo = set(), [m]
        while todo:
            x = todo.pop(0)
            if x in seen:
                continue
            seen.add(x)
            for q in self.parents(x):
                if is_b(self.d["pdg"][q]):
                    # nearest b hadron; climb to the weakly decaying one (no b-hadron daughter)
                    while any(is_b(self.d["pdg"][k]) for k in self.kids(q)):
                        q = next(k for k in self.kids(q) if is_b(self.d["pdg"][k]))
                    return q
                todo.append(q)
        return None

    def final_state(self, m):
        out, todo = [], [m]
        while todo:
            x = todo.pop()
            k = self.kids(x)
            if not k or abs(self.d["pdg"][x]) in (111, 211, 321, 2212, 11, 13, 22, 130, 310, 3122, 12, 14, 16, 2112):
                out.append(x)
            else:
                todo.extend(k)
        return out


def label(ev, reco_indices):
    dau, ancestors, info = [], [], []
    for r in reco_indices:
        mcs = ev.mc_of.get(int(r), [])
        if not mcs:
            info.append({"reco": int(r), "mc": None}); ancestors.append(None); continue
        main = max(mcs, key=lambda m: ev.d["px"][m] ** 2 + ev.d["py"][m] ** 2 + ev.d["pz"][m] ** 2)  # leading link; all kept
        par = [ev.d["pdg"][q] for q in ev.parents(main)]
        info.append({"reco": int(r), "mc_pdg": [ev.d["pdg"][m] for m in mcs], "n_mc": len(mcs),
                     "parent_pdg": par[:1], "parent": name(par[0]) if par else None})
        anc = {ev.b_ancestor(m) for m in mcs} - {None}
        ancestors.append(anc.pop() if len(anc) == 1 else (None if not anc else "multi"))
        dau.append(main)
    a = [x for x in ancestors if x is not None and x != "multi"]
    if len(a) == len(reco_indices) and len(set(a)) == 1:
        bh = a[0]
        direct = sorted(name(ev.d["pdg"][k]) for k in ev.kids(bh))
        fs = ev.final_state(bh)
        used = {m for r in reco_indices for m in ev.mc_of.get(int(r), [])}
        missing = sorted(name(ev.d["pdg"][m]) for m in fs if m not in used and abs(ev.d["pdg"][m]) not in (12, 14, 16))
        cls = f"same b hadron: {name(ev.d['pdg'][bh])} -> {' '.join(direct)}"
        return cls, {"daughters": info, "b": name(ev.d["pdg"][bh]), "direct": direct, "missing": missing}
    nb = len(set(x for x in ancestors if x not in (None, "multi")))
    cls = "two b hadrons" if nb >= 2 else ("b + non-b" if nb == 1 else "no b")
    return cls, {"daughters": info}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=SPEC)
    ap.add_argument("--study", required=True)
    ap.add_argument("--sample", default="zbb")
    ap.add_argument("--model-dir", type=Path, help="score unfiltered files with this XGBoost model")
    ap.add_argument("--cut", type=float, required=True)
    ap.add_argument("--mass-window", type=float, nargs=2, required=True)
    ap.add_argument("--split", choices=["all", "test"], default="all",
                    help="test: only events in the model's test split (training-slice files)")
    ap.add_argument("--max-files", type=int, default=0)
    ap.add_argument("--dimuon-veto", action="store_true",
                    help="mumu: veto m(mumu) in phi [0.98,1.06], J/psi [2.9,3.2], psi(2S) [3.55,3.80] GeV; "
                         "vetoed candidates are counted separately per window")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    p, idx = SPEC[a.mode]
    status = REPO / f"work/condor_tasks/{a.study}/stage1/status"
    files = sorted(glob.glob(str(status / f"{a.sample}_chunk*.json")), key=lambda f: int(f.split("chunk")[-1][:-5]))
    booster = feats = None
    if a.model_dir:
        import xgboost as xgb
        summ = json.loads((a.model_dir / "training_summary.json").read_text())
        feats = summ["features"]; booster = xgb.Booster(); booster.load_model(str(a.model_dir / "model.json"))
        import train_mode_bdt as tm
    n_files = n_events = 0
    counts, decays, photon_parent, records = collections.Counter(), collections.Counter(), collections.Counter(), []
    vetoed = collections.Counter()
    for f in files:
        st = json.load(open(f))
        if st.get("state") != "done":
            continue
        if a.max_files and n_files >= a.max_files:
            break
        out = st["staged"][0]
        central = st["command"].split()[-1]
        t = uproot.open(XRD + out)["events"]
        n_files += 1
        n_events += int(uproot.open(XRD + out)["eventsProcessed"].member("fVal"))
        if t.num_entries == 0:
            continue
        keys = t.keys()
        fx, fe = FINGERPRINT[a.mode]
        cols = [f"{p}_mass", f"{p}_truth_matched", "event_entry", "reco_mc_index", fe] + idx + \
            (["bs_dimuon_mass"] if a.mode == "mumu" else [])
        sc = f"{p}_bdt_score" if f"{p}_bdt_score" in keys else ("v5_bdt_score" if "v5_bdt_score" in keys else None)
        arr = t.arrays(cols + ([sc] if sc else []) + (feats if (sc is None and feats) else []))
        s = arr[sc] if sc else scores(arr, p, feats, booster)
        m = arr[f"{p}_mass"]
        sel = (s > a.cut) & (m > a.mass_window[0]) & (m < a.mass_window[1])
        if a.mode == "mumu" and a.dimuon_veto:
            mm = arr.bs_dimuon_mass
            for wn, (lo, hi) in VETO.items():
                inw = sel & (mm > lo) & (mm < hi)
                vetoed[wn] += int(ak.sum(inw))
                sel = sel & ~((mm > lo) & (mm < hi))
        if a.split == "test":
            code = tm.split_code(["zbb"] * len(arr), [Path(out).name] * len(arr), ak.to_numpy(arr.event_entry))
            sel = sel & (code == 2)[:, None]
        rows = np.flatnonzero(ak.to_numpy(ak.any(sel, axis=1)))
        if not len(rows):
            continue
        ct = uproot.open(central)["events"]
        ci = entry_map.CentralIndex(ct)
        for r in rows:
            cs = np.flatnonzero(ak.to_numpy(sel[r]))
            ix = int(arr[fx][r][cs[0]])
            j = ci.find(len(arr.reco_mc_index[r]), ix, arr[fe][r][cs[0]], arr.reco_mc_index[r][ix])
            if j < 0:
                counts["entry not found"] += len(cs)
                continue
            ev = Event(ct, j)
            for c in cs:
                tmatch = int(arr[f"{p}_truth_matched"][r][c]) == 1
                cls, info = ("signal", {}) if tmatch else label(ev, [arr[x][r][c] for x in idx])
                key = cls if not cls.startswith("same b") else "same b hadron"
                counts[key] += 1
                if cls.startswith("same b"):
                    decays[cls + (f"  [missing: {' '.join(info['missing'])}]" if info.get("missing") else "")] += 1
                for d in info.get("daughters", []):
                    if d.get("mc_pdg") and 22 in d["mc_pdg"]:
                        photon_parent[f"{d.get('parent')} (n_mc={d['n_mc']})"] += 1
                records.append({"file": out, "event_entry": int(arr.event_entry[r]), "central_entry": j, "slot": int(c),
                                "mass": float(m[r][c]), "score": float(s[r][c]), "class": cls, **info})
    res = {"mode": a.mode, "study": a.study, "cut": a.cut, "mass_window": a.mass_window, "split": a.split,
           "files": n_files, "events_processed": n_events, "candidates": sum(counts.values()),
           "classes": dict(counts.most_common()), "top_decays": dict(decays.most_common(40)),
           "photon_origin": dict(photon_parent.most_common(20)), "dimuon_vetoed": dict(vetoed), "records": records}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=str) + "\n")
    print(json.dumps({k: res[k] for k in ("files", "events_processed", "candidates", "classes", "photon_origin", "dimuon_vetoed")}, indent=1))
    for k, v in list(decays.most_common(15)):
        print(f"{v:5d}  {k}")


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import entry_map  # noqa: E402
    main()
