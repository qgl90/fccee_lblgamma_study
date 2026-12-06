#!/usr/bin/env python3
"""B -> gamma gamma Zbb candidates: one truth record per candidate for the pi0-topology follow-ups
(partner-threshold scan, origin of reco photons without an MC photon, unrelated overlaps, BDT-cut scan).

Companion of gg_design_breakdown.py (same inputs, same truth readback, same merge rules); that script
stays frozen as the source of docs/data/gg_design_breakdown_cut0p4_20261206.json. Here nothing is
classified: per candidate photon the raw truth facts are stored and the classification is done offline
(gg_pi0_followups.py), so the thresholds can be scanned without rereading the central EDM4hep.

Selection: emulated gg_mass_calo_<design> in --window for at least one design and BDT score > --cut
(--cut -1 = no BDT cut). Slice files (zbb_v5_mva_gg): score computed, test-split events only.
Soft-cut files (zbb_v5_bdt_gg): stored score (> 0.05 by construction); --no-soft to skip them.
Truth is read back after the candidate selection (label only). The central entry is found with
entry_map.CentralIndex (event_entry = rdfentry_ is not the input entry in multithreaded jobs).

Per photon k = 1, 2 (columns p<k>_*):
  nlink        MC photons linked to the reco neutral (0 = "no MC photon")
  seed_e/eta   leading linked MC photon; parent / gparent = |PDG| of its parent and grandparent
  nonph_pdg    for nlink == 0: |PDG| of the highest-energy MC particle linked (any species), 0 if none;
  nonph_parent its parent |PDG|; nonph_e its energy
  sib_e/eta    leading sibling photon of a pi0/eta parent (-1 if none, e.g. Dalitz)
  sib_reco     how the sibling is reconstructed in Delphes: 0 not linked, 1 linked to the same reco
               particle as the seed, 2 linked to another reco particle; sib_reco_e that particle's energy
  merged_<d>   sibling merged with the seed under design d's rule (tower or distance)
plus per design: mass_<d>, stored nmerged of photon 1 (nmerged1_<d>).

Usage: myenv/run python studies/mva/gg_pi0_records.py --model-dir <gg model> --cut -1 --slice-files 20 \
          --no-soft --out <records.parquet>
"""
import argparse
import glob
import json
import math
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import pandas as pd
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
import entry_map  # noqa: E402
import gg_design_breakdown as gb  # noqa: E402
import train_mode_bdt as tm  # noqa: E402

REPO = gb.REPO


def eta(p):
    pt = math.hypot(p[0], p[1])
    return math.asinh(p[2] / pt) if pt > 0 else math.copysign(10.0, p[2])


class Event(gb.Event):
    def __init__(self, tree, entry):
        super().__init__(tree, entry)
        a = tree.arrays(["ReconstructedParticles/ReconstructedParticles.energy"], entry_start=entry,
                        entry_stop=entry + 1, how=tuple)
        self.reco_e = ak.to_list(a[0][0])
        self.reco_of = {}
        for r, s in zip(self.d["arec"], self.d["asim"]):
            self.reco_of.setdefault(s, []).append(r)

    def parent(self, m):
        par = self.d["par"][self.d["pb"][m]:self.d["pe"][m]]
        return par[0] if par else -1


def photon_record(ev, reco, designs):
    reco = int(reco)
    r = {"nlink": 0, "seed_e": -1.0, "seed_eta": 0.0, "parent": 0, "gparent": 0, "nonph_pdg": 0,
         "nonph_parent": 0, "nonph_e": -1.0, "sib_e": -1.0, "sib_eta": 0.0, "sib_reco": -1, "sib_reco_e": -1.0}
    r.update({f"merged_{d['name']}": False for d in designs})
    links = ev.mc_of.get(reco, [])
    ph = [m for m in links if ev.d["pdg"][m] == 22]
    r["nlink"] = len(ph)
    if not ph:
        if links:
            m = max(links, key=ev.e)
            r["nonph_pdg"] = abs(ev.d["pdg"][m]); r["nonph_e"] = ev.e(m)
            pm = ev.parent(m)
            r["nonph_parent"] = abs(ev.d["pdg"][pm]) if pm >= 0 else 0
        return r
    seed = max(ph, key=ev.e)
    r["seed_e"] = ev.e(seed); r["seed_eta"] = eta(ev.p(seed))
    par = ev.parent(seed)
    if par < 0:
        return r
    r["parent"] = abs(ev.d["pdg"][par])
    gp = ev.parent(par)
    r["gparent"] = abs(ev.d["pdg"][gp]) if gp >= 0 else 0
    if r["parent"] not in (111, 221):
        return r
    sibs = [k for k in ev.d["dau"][ev.d["db"][par]:ev.d["de"][par]] if k != seed and ev.d["pdg"][k] == 22]
    if not sibs:
        return r
    s = max(sibs, key=ev.e)
    r["sib_e"] = ev.e(s); r["sib_eta"] = eta(ev.p(s))
    rs = ev.reco_of.get(s, [])
    if not rs:
        r["sib_reco"] = 0
    elif reco in rs:
        r["sib_reco"] = 1
    else:
        r["sib_reco"] = 2; r["sib_reco_e"] = float(ev.reco_e[rs[0]])
    for d in designs:
        r[f"merged_{d['name']}"] = bool(gb.merged(ev.p(seed), ev.v(seed), ev.p(s), ev.v(s), d))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--cut", type=float, default=0.4, help="BDT score cut; -1 = none")
    ap.add_argument("--window", type=float, nargs=2, default=(4.9, 5.7))
    ap.add_argument("--slice-files", type=int, default=0, help="use the first N slice files (0 = all)")
    ap.add_argument("--no-soft", action="store_true", help="skip the soft-cut files")
    ap.add_argument("--shard", type=int, nargs=2, default=(0, 1), metavar=("I", "N"),
                    help="process every N-th file starting at I (merge the outputs afterwards)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import xgboost as xgb
    summ = json.loads((a.model_dir / "training_summary.json").read_text())
    feats = summ["features"]; bst = xgb.Booster(); bst.load_model(str(a.model_dir / "model.json"))
    cfg = {d["name"]: d for d in json.loads((REPO / "config/calo_designs_v1.json").read_text())["designs"]}
    designs = [cfg[n] for n in gb.DESIGNS]
    D = gb.DESIGNS
    rows_out, meta = [], {"files": {}, "processed_events": {}, "effective_zbb_events": 0.0}
    passes = [("zbb_v5_mva_gg", True)] + ([] if a.no_soft else [("zbb_v5_bdt_gg", False)])
    for study, slice_ in passes:
        st_files = sorted(glob.glob(str(REPO / f"work/condor_tasks/{study}/stage1/status/zbb_chunk*.json")),
                          key=lambda s: int(Path(s).stem.replace("zbb_chunk", "")))
        nused = 0
        for sf in st_files:
            st = json.load(open(sf))
            if st.get("state") != "done":
                continue
            if slice_ and a.slice_files and nused >= a.slice_files:
                break
            nused += 1
            if (nused - 1) % a.shard[1] != a.shard[0]:
                continue
            out = st["staged"][0]; central = st["command"].split()[-1]
            f = uproot.open(gb.XRD + out)
            evp = int(f["eventsProcessed"].member("fVal"))
            meta["processed_events"][study] = meta["processed_events"].get(study, 0) + evp
            meta["effective_zbb_events"] += 0.25 * evp if slice_ else evp
            t = f["events"]
            if t.num_entries == 0:
                continue
            cols = ["event_entry", "gg_mass", "gg_photon1_index", "gg_photon2_index", "gg_photon1_energy", "reco_mc_index"] + \
                   [f"gg_mass_calo_{d}" for d in D] + [f"gg_gamma_nmerged_calo_{d}" for d in D]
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
            inwin = None
            for d in D:
                md = arr[f"gg_mass_calo_{d}"]
                w = (md > a.window[0]) & (md < a.window[1])
                inwin = w if inwin is None else (inwin | w)
            base = (score > a.cut) & test[:, None] & inwin
            rows = np.flatnonzero(ak.to_numpy(ak.any(base, axis=1)))
            if not len(rows):
                continue
            ct = uproot.open(central)["events"]
            ci = entry_map.CentralIndex(ct)
            for r in rows:
                cs = np.flatnonzero(ak.to_numpy(base[r]))
                i1 = int(arr.gg_photon1_index[r][cs[0]])
                j = ci.find(len(arr.reco_mc_index[r]), i1, arr.gg_photon1_energy[r][cs[0]], arr.reco_mc_index[r][i1])
                if j < 0:
                    continue
                ev = Event(ct, j)
                for c in cs:
                    rec = {"study": study, "file": Path(out).name, "event_entry": int(arr.event_entry[r]), "central_entry": j,
                           "candidate_slot": int(c), "candidates_in_event": int(len(arr.gg_mass[r])),
                           "score": float(score[r][c]), "gg_mass": float(arr.gg_mass[r][c])}
                    for d in D:
                        rec[f"mass_{d}"] = float(arr[f"gg_mass_calo_{d}"][r][c])
                        rec[f"nmerged1_{d}"] = int(arr[f"gg_gamma_nmerged_calo_{d}"][r][c])
                    for k, idx in ((1, arr.gg_photon1_index[r][c]), (2, arr.gg_photon2_index[r][c])):
                        rec.update({f"p{k}_{x}": v for x, v in photon_record(ev, idx, designs).items()})
                    rows_out.append(rec)
            for k, v in ci.stats.items():
                meta.setdefault("entry_map", {})[k] = meta.setdefault("entry_map", {}).get(k, 0) + v
            print(f"{study} {Path(out).name}: {len(rows)} events, map {dict(ci.stats)}, total records {len(rows_out)}", flush=True)
        meta["files"][study] = nused
    meta.update({"cut": a.cut, "window_gev": list(a.window), "slice_files": a.slice_files, "soft": not a.no_soft,
                 "model_dir": str(a.model_dir), "shard": list(a.shard), "designs": {d["name"]: d for d in designs}})
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows_out).to_parquet(a.out)
    Path(a.out + ".meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    print(f"wrote {len(rows_out)} records to {a.out}; effective Zbb events {meta['effective_zbb_events']:.4g}")


if __name__ == "__main__":
    main()
