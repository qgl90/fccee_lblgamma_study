#!/usr/bin/env python3
"""B -> gamma gamma pi0/eta veto per calorimeter design: soft-photon cutoff, resolution terms, granularity.

Follow-up of gg_pi0_veto.py (Delphes IDEA partners only, PI 2026-12-06: "soft photons need a handle on the
cutoff, together with the resolution terms and the granularity for the pi0 separation of resolved and
unresolved"). Here the whole photon content of the event is emulated per design, with the same model as
analysis/studies/calo_emulation.h (config/calo_designs_v1.json), extended from "candidate + own siblings"
to all photons:
  1. all final-state MC photons (generatorStatus 1, PDG 22) with |eta| <= 3 (Delphes IDEA ECAL coverage);
  2. clustered per design, in descending true energy: a photon joins the first cluster whose seed is in the
     same eta-phi bin (merge_mode tower) or within merge_size mm at the ECAL front face (distance mode);
  3. cluster energy = sum of true energies smeared with sigma^2 = a^2 E + b^2 E^2 + c^2 (stochastic a,
     constant b, electronics noise c), direction = energy-weighted + Gaussian angular noise (tower mode with
     angular < 0: uniform inside the tower, as Delphes);
  4. cutoff t on the smeared cluster energy for veto partners (the scan handle; candidates keep their
     Stage 1 selection).
Noise variants: every design also with c = 20 and 50 MeV (the config has 2 MeV for all designs).
Per candidate photon, its cluster = the cluster of its leading linked MC photon. The pi0/eta sibling of that
photon is "merged" (same cluster: unresolved, not vetoable), "lost" (its cluster below t or outside
acceptance) or a separate partner cluster (resolved; vetoed only if m(cluster, partner) is in the window).
Partners stored: every other cluster with smeared E > 0.03 GeV and m < 0.75 GeV (both windows inside).
Not modelled: charged-hadron/electron showers and their overlaps, photon conversions, cluster-splitting
fluctuations; selection (BDT score, window) stays the Stage 1 one per design.

Samples: signal sig_v5_mva_gg bd2gammagamma, bs2gammagamma (truth-matched, BDT > 0.4, test split, emulated
mass of at least one design in 4.9-5.7 GeV); Zbb the gg_pi0_records.py cut0p4 records (same selection).

Usage:
  myenv/run python studies/mva/gg_pi0_veto_designs.py collect --model-dir <gg model> --records <dir>/cut0p4_s*.parquet \
      --out <dir>/veto_designs.parquet --workers 20
  myenv/run python studies/mva/gg_pi0_veto_designs.py analyze --cands <dir>/veto_designs.parquet \
      --out docs/data/gg_pi0_veto_designs_20261206.json --fig studies/mva/figures/gg_pi0_veto_designs.png
"""
import argparse
import collections
import json
import math
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gg_pi0_veto as gv  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
XRD = gv.XRD
DESIGNS = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
NOISE = [None, 0.02, 0.05]  # None = design value
THRESHOLDS = [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0]
WINDOW = (4.9, 5.7)
ETA_MAX = 3.0
EMIN, MMAX = 0.03, 0.75
KR, KZ = 2250.0, 2500.0
MC = {"pdg": "PDG", "st": "generatorStatus", "px": "momentum.x", "py": "momentum.y", "pz": "momentum.z",
      "vx": "vertex.x", "vy": "vertex.y", "vz": "vertex.z", "pb": "parents_begin", "pe": "parents_end"}


# Energy-dependent photon angle, sigma_theta = 1e-3 sqrt(a^2/E + b^2/E^2 + c^2) rad (a, b, c in mrad), ALFA-card form.
# Card values: upstream IDEA (Delphes PR #226 head 0f85523, config/delphes/card_IDEA_pr226_0f85523.tcl, barrel theta) for the
# IDEA crystal ECAL; ALFA (card_ALFA_pr226_0f85523.tcl, GRAiNITA, theta) for GRAiNITA. Designs without a card: scan of a.
ANG_CARD = {"idea_crystal": ("upstream IDEA card", 0.78, 0.68, 0.07), "grainita": ("ALFA card", 0.80, 0.52, 0.15)}
ANG_SCAN = [("a0.8", 0.8, 0.6, 0.1), ("a2", 2.0, 1.0, 0.3), ("a4", 4.0, 2.0, 0.5)]
SCAN = "noise"  # set by --scan


def configs(scan=None):
    scan = scan or SCAN
    cfg = {d["name"]: d for d in json.loads((REPO / "config/calo_designs_v1.json").read_text())["designs"]}
    out = []
    for d in DESIGNS:
        if scan == "noise":
            for n in NOISE:
                c = dict(cfg[d]); c["electronics"] = c["electronics"] if n is None else n
                c["variant"] = f"noise{int(round(c['electronics'] * 1000))}MeV"
                c["label"] = f"{d}|{c['variant']}"; c["design"] = d
                out.append(c)
            continue
        # angular scan (noise at the design value, 2 MeV)
        variants = [("const", None)] if d == "idea_delphes" else \
            ([(ANG_CARD[d][0], ANG_CARD[d][1:])] if d in ANG_CARD else []) + [(v[0], v[1:]) for v in ANG_SCAN]
        for name, abc in variants:
            c = dict(cfg[d]); c["design"] = d
            c["variant"] = "tower (closure)" if d == "idea_delphes" else name
            if abc is not None:
                c["ang_a"], c["ang_b"], c["ang_c"] = abc
            c["label"] = f"{d}|{c['variant']}"
            out.append(c)
    return out


def impact(px, py, pz, vx, vy, vz):
    p = np.sqrt(px ** 2 + py ** 2 + pz ** 2); ux, uy, uz = px / p, py / p, pz / p
    a = ux ** 2 + uy ** 2; b = 2 * (vx * ux + vy * uy); c = vx ** 2 + vy ** 2 - KR ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(a > 1e-12, (-b + np.sqrt(np.maximum(b * b - 4 * a * c, 0))) / (2 * a), 1e12)
        z = vz + t * uz
        t = np.where(np.abs(z) > KZ, (np.where(uz > 0, KZ, -KZ) - vz) / uz, t)
    return np.stack([vx + t * ux, vy + t * uy, vz + t * uz], 1)


class EventPhotons:
    """Final-state MC photons in acceptance, with parent index/pdg."""

    def __init__(self, tree, j):
        cols = {k: f"Particle/Particle.{v}" for k, v in MC.items()}
        cols.update({"par": "Particle#0/Particle#0.index", "arec": "MCRecoAssociations#0/MCRecoAssociations#0.index",
                     "asim": "MCRecoAssociations#1/MCRecoAssociations#1.index"})
        a = tree.arrays(list(cols.values()), entry_start=j, entry_stop=j + 1, how=dict)
        d = {k: np.asarray(a[v][0]) for k, v in cols.items()}
        pt = np.hypot(d["px"], d["py"])
        with np.errstate(divide="ignore", invalid="ignore"):
            eta = np.arcsinh(d["pz"] / pt)
        sel = (d["pdg"] == 22) & (d["st"] == 1) & (pt > 0) & (np.abs(eta) <= ETA_MAX)
        self.mc = np.flatnonzero(sel)
        self.pos = {int(m): i for i, m in enumerate(self.mc)}
        self.px, self.py, self.pz = d["px"][sel].astype(float), d["py"][sel].astype(float), d["pz"][sel].astype(float)
        self.e = np.sqrt(self.px ** 2 + self.py ** 2 + self.pz ** 2)
        self.eta, self.phi = eta[sel], np.arctan2(self.py, self.px)
        self.x = impact(self.px, self.py, self.pz, d["vx"][sel].astype(float), d["vy"][sel].astype(float), d["vz"][sel].astype(float))
        par = np.array([d["par"][d["pb"][m]] if d["pe"][m] > d["pb"][m] else -1 for m in self.mc], dtype=np.int64)
        self.par = par
        self.par_pdg = np.array([abs(d["pdg"][p]) if p >= 0 else 0 for p in par])
        self.links = collections.defaultdict(list)
        for r, s in zip(d["arec"], d["asim"]):
            self.links[int(r)].append(int(s))
        self.all_pdg, self.all_p = d["pdg"], (d["px"], d["py"], d["pz"])

    def seed_of(self, reco):
        """Index (into the photon list) of the leading MC photon linked to a reco neutral, or -1."""
        ph = [self.pos[s] for s in self.links.get(int(reco), []) if s in self.pos]
        return max(ph, key=lambda i: self.e[i]) if ph else -1

    def cluster(self, c):
        """Cluster assignment per photon for design c (seed-based, descending energy)."""
        order = np.argsort(-self.e)
        lab = np.full(len(self.e), -1); seeds = []
        if c["merge_mode"] == "tower":
            s = c["merge_size"]; key = {}
            ie, ip = np.floor(self.eta / s).astype(int), np.floor(self.phi / s).astype(int)
            for i in order:
                k = (ie[i], ip[i])
                if k not in key:
                    key[k] = len(seeds); seeds.append(i)
                lab[i] = key[k]
        else:
            sx = np.empty((0, 3))
            for i in order:
                if len(seeds):
                    dd = np.linalg.norm(sx - self.x[i], axis=1)
                    k = int(np.argmin(dd))
                    if dd[k] < c["merge_size"]:
                        lab[i] = k; continue
                lab[i] = len(seeds); seeds.append(i); sx = np.vstack([sx, self.x[i]])
        return lab, np.asarray(seeds)

    def smear(self, lab, seeds, c, rng):
        n = len(seeds)
        E = np.bincount(lab, weights=self.e, minlength=n)
        P = np.stack([np.bincount(lab, weights=w, minlength=n) for w in (self.px, self.py, self.pz)], 1)
        sig = np.sqrt(c["stochastic"] ** 2 * E + c["constant"] ** 2 * E ** 2 + c["electronics"] ** 2)
        Es = E + sig * rng.standard_normal(n)
        u = P / np.linalg.norm(P, axis=1, keepdims=True)
        if c["merge_mode"] == "tower" and c["angular"] < 0:
            s = c["merge_size"]
            eta = np.arcsinh(u[:, 2] / np.hypot(u[:, 0], u[:, 1])); phi = np.arctan2(u[:, 1], u[:, 0])
            eta = (np.floor(eta / s) + rng.random(n)) * s; phi = (np.floor(phi / s) + rng.random(n)) * s
            th = 2 * np.arctan(np.exp(-eta))
            u = np.stack([np.sin(th) * np.cos(phi), np.sin(th) * np.sin(phi), np.cos(th)], 1)
        elif c.get("ang_a", -1) >= 0:
            ee = np.maximum(Es, 0.01)
            sa = 1e-3 * np.sqrt(c["ang_a"] ** 2 / ee + c["ang_b"] ** 2 / ee ** 2 + c["ang_c"] ** 2)
            u = u + sa[:, None] * rng.standard_normal((n, 3))
            u /= np.linalg.norm(u, axis=1, keepdims=True)
        elif c["angular"] > 0:
            u = u + c["angular"] * rng.standard_normal((n, 3))
            u /= np.linalg.norm(u, axis=1, keepdims=True)
        return Es, u


def candidate_rows(ev, cands, cfgs, tag):
    """cands: list of dicts with i1, i2 (reco indices) + metadata. One output row per (candidate, config)."""
    out = []
    s1 = [ev.seed_of(c["i1"]) for c in cands]; s2 = [ev.seed_of(c["i2"]) for c in cands]
    for ic, c in enumerate(cfgs):
        lab, seeds = ev.cluster(c)
        rng = np.random.default_rng([tag, ic])
        Es, u = ev.smear(lab, seeds, c, rng)
        for cand, a1, a2 in zip(cands, s1, s2):
            row = {k: v for k, v in cand.items() if k not in ("i1", "i2")}
            row["config"] = c["label"]; row["design"] = c["design"]; row["noise_mev"] = int(round(c["electronics"] * 1000))
            row["variant"] = c["variant"]
            if a1 < 0 or a2 < 0:
                row["status"] = "no MC seed"; out.append(row); continue
            k1, k2 = lab[a1], lab[a2]
            if k1 == k2:
                row["status"] = "candidate photons in one cluster"; out.append(row); continue
            row["status"] = "ok"
            pe, pm, pk, pt = [], [], [], []
            for k, (kc, a) in enumerate(((k1, a1), (k2, a2)), 1):
                # own pi0/eta sibling
                row[f"p{k}_parent"] = int(ev.par_pdg[a])
                sib = [i for i in np.flatnonzero(ev.par == ev.par[a]) if i != a] if ev.par_pdg[a] in (111, 221) else []
                if not sib:
                    row[f"p{k}_sib"] = "none" if ev.par_pdg[a] not in (111, 221) else "out of acceptance or Dalitz"
                    row[f"p{k}_sib_e"] = -1.0
                else:
                    sb = max(sib, key=lambda i: ev.e[i]); ks = lab[sb]
                    if ks == kc:
                        row[f"p{k}_sib"] = "merged"; row[f"p{k}_sib_e"] = -1.0
                    elif ks in (k1, k2):
                        row[f"p{k}_sib"] = "in other candidate"; row[f"p{k}_sib_e"] = -1.0
                    else:
                        row[f"p{k}_sib"] = "separate"; row[f"p{k}_sib_e"] = float(Es[ks])
                        row[f"p{k}_sib_m"] = float(math.sqrt(max(2 * Es[kc] * Es[ks] * (1 - float(u[kc] @ u[ks])), 0)))
                others = np.ones(len(seeds), bool); others[[k1, k2]] = False
                others &= Es > EMIN
                idx = np.flatnonzero(others)
                m = np.sqrt(np.maximum(2 * Es[kc] * Es[idx] * (1 - u[idx] @ u[kc]), 0))
                keep = m < MMAX
                sibk = lab[max(sib, key=lambda i: ev.e[i])] if sib else -2
                pe += list(Es[idx][keep]); pm += list(m[keep]); pk += [k] * int(keep.sum()); pt += list(idx[keep] == sibk)
            row["cl1_e"], row["cl2_e"] = float(Es[k1]), float(Es[k2])
            row["part_e"], row["part_m"], row["part_k"], row["part_true"] = pe, pm, pk, pt
            out.append(row)
    return out


def _sel_signal(arr, score, test, ak):
    inwin = None
    for d in DESIGNS:
        md = arr[f"gg_mass_calo_{d}"]
        w = (md > WINDOW[0]) & (md < WINDOW[1])
        inwin = w if inwin is None else (inwin | w)
    return (score > 0.4) & (arr.gg_truth_matched == 1) & inwin & test[:, None]


def job(arg):
    import awkward as ak
    import uproot
    import entry_map
    import train_mode_bdt as tm
    kind, sample, stage1, central, model_dir, recs, scan = arg
    cfgs = configs(scan)
    t = uproot.open(XRD + stage1)["events"]
    if t.num_entries == 0:
        return [], {}
    cols = ["event_entry", "gg_photon1_index", "gg_photon2_index", "gg_photon1_energy", "reco_mc_index"] + \
           [f"gg_mass_calo_{d}" for d in DESIGNS]
    ct = uproot.open(central)["events"]
    out, stats = [], collections.Counter()
    if kind == "signal":
        import xgboost as xgb
        summ = json.loads((Path(model_dir) / "training_summary.json").read_text())
        feats = summ["features"]; bst = xgb.Booster(); bst.load_model(str(Path(model_dir) / "model.json"))
        arr = t.arrays(list(dict.fromkeys(cols + ["gg_truth_matched"] + feats)))
        n = ak.to_numpy(ak.num(arr.gg_photon1_index))
        X = np.column_stack([ak.to_numpy(ak.flatten(arr[c])).astype(np.float32) for c in feats])
        X[~np.isfinite(X)] = -999.0
        score = ak.unflatten(bst.predict(xgb.DMatrix(X)), n)
        test = tm.split_code([sample] * len(arr), [Path(stage1).name] * len(arr), ak.to_numpy(arr.event_entry)) == 2
        base = _sel_signal(arr, score, test, ak)
        ci = entry_map.CentralIndex(ct)
        events = []
        for r in np.flatnonzero(ak.to_numpy(ak.any(base, axis=1))):
            cs = np.flatnonzero(ak.to_numpy(base[r]))
            i1 = int(arr.gg_photon1_index[r][cs[0]])
            j = ci.find(len(arr.reco_mc_index[r]), i1, arr.gg_photon1_energy[r][cs[0]], arr.reco_mc_index[r][i1])
            if j >= 0:
                events.append((r, j, list(cs), [float(score[r][c]) for c in cs]))
        stats.update(ci.stats)
    else:
        arr = t.arrays(cols)
        pos = {int(e): i for i, e in enumerate(ak.to_numpy(arr.event_entry))}
        byev = collections.defaultdict(list)
        for rec in recs:
            byev[(pos[rec["event_entry"]], rec["central_entry"])].append((rec["candidate_slot"], rec["score"]))
        events = [(r, j, [c for c, _ in v], [s for _, s in v]) for (r, j), v in sorted(byev.items(), key=lambda x: x[0][1])]
    for r, j, cs, sc in events:
        ev = EventPhotons(ct, j)
        cands = []
        for c, s in zip(cs, sc):
            d = {"role": kind, "sample": sample, "file": Path(stage1).name, "event_entry": int(arr.event_entry[r]),
                 "central_entry": int(j), "candidate_slot": int(c), "score": s,
                 "i1": int(arr.gg_photon1_index[r][c]), "i2": int(arr.gg_photon2_index[r][c])}
            d.update({f"mass_{dn}": float(arr[f"gg_mass_calo_{dn}"][r][c]) for dn in DESIGNS})
            cands.append(d)
        tag = zlib.crc32(f"{Path(stage1).name}:{sample}:{j}".encode())
        out += candidate_rows(ev, cands, cfgs, tag)
    return out, dict(stats)


def collect(a):
    jobs = []
    for (sample, stage1), (_, central) in sorted(gv.staged_map("sig_v5_mva_gg").items()):
        if sample in gv.SIGNALS:
            jobs.append(("signal", sample, stage1, central, str(a.model_dir), None, a.scan))
    recs = pd.concat([pd.read_parquet(p) for p in a.records], ignore_index=True)
    inwin = np.zeros(len(recs), bool)
    for d in DESIGNS:
        inwin |= (recs[f"mass_{d}"] > WINDOW[0]).to_numpy() & (recs[f"mass_{d}"] < WINDOW[1]).to_numpy()
    recs = recs[(recs.score > 0.4) & inwin]
    sm = {}
    for (study, f), g in recs.groupby(["study", "file"]):
        if study not in sm:
            sm[study] = gv.staged_map(study)
        stage1, central = sm[study][f]
        jobs.append(("zbb", study, stage1, central, None, g.to_dict("records"), a.scan))
    if a.max_files:
        jobs = [j for j in jobs if j[0] == "signal"][:a.max_files] + [j for j in jobs if j[0] == "zbb"][:a.max_files]
    print(f"jobs: signal {sum(j[0] == 'signal' for j in jobs)}, zbb {sum(j[0] == 'zbb' for j in jobs)} ({len(recs)} Zbb candidates)", flush=True)
    rows, emap = [], collections.Counter()
    with ProcessPoolExecutor(a.workers) as ex:
        for i, (o, s) in enumerate(ex.map(job, jobs, chunksize=4)):
            rows += o; emap.update(s)
            if i % 250 == 0:
                print(f"job {i}/{len(jobs)}, rows {len(rows)}", flush=True)
    df = pd.DataFrame(rows)
    df.to_parquet(a.out)
    Path(a.out + ".meta.json").write_text(json.dumps({"model_dir": str(a.model_dir), "records": a.records,
                                                      "signal_entry_map": dict(emap), "configs": configs(a.scan), "scan": a.scan,
                                                      "eta_max": ETA_MAX, "partner_emin": EMIN, "partner_mmax": MMAX,
                                                      "window_gev": WINDOW, "cut": 0.4}, indent=1) + "\n")
    print("wrote", a.out, df.groupby("role").size().to_dict(), df.status.value_counts().to_dict())


def veto_emax(df, win):
    """Per row: highest partner energy with m in the window (0 if none) -> vetoed at cutoff t iff > t."""
    out = np.zeros(len(df))
    for i, (es, ms) in enumerate(zip(df.part_e, df.part_m)):
        es, ms = np.asarray(es), np.asarray(ms)
        s = (ms > win[0]) & (ms < win[1])
        if s.any():
            out[i] = es[s].max()
    return out


def sib_class(df, k, t):
    s, e = df[f"p{k}_sib"].to_numpy(), df[f"p{k}_sib_e"].to_numpy()
    out = np.where(s == "merged", "merged", np.where(s == "separate", np.where(e > t, "resolved", "lost"),
                   np.where(s == "out of acceptance or Dalitz", "lost", "direct")))
    return out


def analyze(a):
    df = pd.read_parquet(a.cands)
    meta = json.loads(Path(a.cands + ".meta.json").read_text())
    df = df[df.status == "ok"].copy()
    res = {"inputs": {"cands": a.cands, "signal_entry_map": meta["signal_entry_map"]}, "scan": meta.get("scan", "noise"),
           "configs": {}, "notes": __doc__.split("Usage")[0]}
    for lab, g in df.groupby("config", sort=False):
        d = g.design.iloc[0]
        g = g[(g[f"mass_{d}"] > WINDOW[0]) & (g[f"mass_{d}"] < WINDOW[1])]
        z, sg = g[g.role == "zbb"], {s: g[g["sample"] == s] for s in gv.SIGNALS}
        # windows from the true pairs (resolved sibling, partner > 0.1 GeV), per config
        tm = {111: [], 221: []}
        for k in (1, 2):
            sel = (z[f"p{k}_sib"] == "separate") & z[f"p{k}_parent"].isin((111, 221)) & (z[f"p{k}_sib_e"] > 0.1)
            for p, m in zip(z[f"p{k}_parent"][sel], z[f"p{k}_sib_m"][sel]):
                tm[int(p)].append(m)
        wins = {p: [float(x) for x in np.quantile(tm[p], [0.05, 0.95])] for p in tm}
        ve = {nm: {"zbb": veto_emax(z, wins[p]), **{s: veto_emax(sg[s], wins[p]) for s in sg}} for nm, p in (("pi0", 111), ("eta", 221))}
        r = {"design": d, "noise_mev": int(g.noise_mev.iloc[0]), "variant": g.variant.iloc[0], "windows_gev": {"pi0": wins[111], "eta": wins[221]},
             "true_pairs": {"pi0": len(tm[111]), "eta": len(tm[221])},
             "n": {"zbb": int(len(z)), **{s: int(len(v)) for s, v in sg.items()}}, "classes": {}, "pi0_veto": {}, "combined": []}
        for t in THRESHOLDS:
            c1, c2 = sib_class(z, 1, t), sib_class(z, 2, t)
            cc = np.full(len(z), "direct", dtype=object)
            for c in ("lost", "merged", "resolved"):
                cc[(c1 == c) | (c2 == c)] = c
            r["classes"][str(t)] = {c: int((cc == c).sum()) for c in ("resolved", "merged", "lost", "direct")}
            r["pi0_veto"][str(t)] = {"zbb_removed": float((ve["pi0"]["zbb"] > t).mean()),
                                     **{f"signal_lost_{s}": float((ve["pi0"][s] > t).mean()) for s in sg}}
        for tp in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
            for te in (None, 0.5, 1.0, 2.0):
                kz = 1 - ((ve["pi0"]["zbb"] > tp) | ((ve["eta"]["zbb"] > te) if te else False)).mean()
                ks = {s: 1 - ((ve["pi0"][s] > tp) | ((ve["eta"][s] > te) if te else False)).mean() for s in sg}
                ksm = float(np.mean(list(ks.values())))
                r["combined"].append({"pi0_t": tp, "eta_t": te, "signal_kept": {s: float(v) for s, v in ks.items()},
                                      "zbb_kept": float(kz), "fom": ksm / math.sqrt(max(kz, 1e-9))})
        best = max(r["combined"], key=lambda x: x["fom"])
        r["best"] = best
        res["configs"][lab] = r
        print(f"{lab:28s} n={r['n']} pi0 win={np.round(wins[111], 3)} eta win={np.round(wins[221], 3)} "
              f"best pi0 t={best['pi0_t']} eta t={best['eta_t']} fom={best['fom']:.2f} kept s={best['signal_kept']} b={best['zbb_kept']:.3f}")
        for t in (0.1, 0.2, 0.5, 2.0):
            print(f"    t={t}: classes {r['classes'][str(t)]}  pi0 veto {r['pi0_veto'][str(t)]}")
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    if a.fig:
        (plot_angular if res["scan"] == "angular" else plot)(res, a.fig)


def plot_angular(res, fig_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    vcol = {"tower (closure)": "#257de0", "upstream IDEA card": "#f47230", "ALFA card": "#ee7fac",
            "a0.8": "#00b894", "a2": "#f2a600", "a4": "#7b5ea7"}
    ds = list(dict.fromkeys(r["design"] for r in res["configs"].values()))
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    seen = set()
    for i, d in enumerate(ds):
        rs = [r for r in res["configs"].values() if r["design"] == d]
        w = 0.8 / len(rs)
        for j, r in enumerate(rs):
            x = i - 0.4 + (j + 0.5) * w
            sl = 100 * np.mean([v for k, v in r["pi0_veto"]["0.2"].items() if k.startswith("signal")])
            wd = 1000 * (r["windows_gev"]["pi0"][1] - r["windows_gev"]["pi0"][0])
            lab = r["variant"] if r["variant"] not in seen else None; seen.add(r["variant"])
            axs[0].bar(x, sl, w * 0.9, color=vcol[r["variant"]], edgecolor="white", linewidth=1, label=lab)
            axs[1].bar(x, wd, w * 0.9, color=vcol[r["variant"]], edgecolor="white", linewidth=1)
    for ax, yl, tt in ((axs[0], "signal lost [%] (mean B0, Bs)", "π0 veto at t = 0.2 GeV: signal cost"),
                       (axs[1], "π0 window width [MeV] (5–95% of true pairs)", "π0 mass window width")):
        ax.set_xticks(range(len(ds))); ax.set_xticklabels(ds, rotation=20, fontsize=8); ax.set_ylabel(yl)
        ax.set_title(tt + " vs angular term σθ = √(a²/E + b²/E² + c²)", fontsize=10)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].legend(fontsize=7.5, frameon=False, title="angular term", title_fontsize=8)
    fig.tight_layout(); fig.savefig(fig_path, dpi=130)
    print("wrote", fig_path)


def plot(res, fig_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = {"idea_delphes": "#257de0", "idea_crystal": "#f47230", "cld": "#00b894", "allegro": "#f2a600",
            "grainita": "#ee7fac", "best": "#7b5ea7"}
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    for lab, r in res["configs"].items():
        if r["noise_mev"] != 2:
            continue
        d = r["design"]; ts = [float(t) for t in r["pi0_veto"]]
        sl = [100 * np.mean([v for k, v in x.items() if k.startswith("signal")]) for x in r["pi0_veto"].values()]
        zr = [100 * x["zbb_removed"] for x in r["pi0_veto"].values()]
        axs[0].plot(ts, zr, "-o", color=cols[d], lw=2, ms=5, label=d)
        axs[0].plot(ts, sl, "--s", color=cols[d], lw=1.5, ms=4)
        n = [sum(v.values()) for v in r["classes"].values()]
        axs[1].plot(ts, [100 * v["resolved"] / m for v, m in zip(r["classes"].values(), n)], "-o", color=cols[d], lw=2, ms=5, label=d)
        axs[1].plot(ts, [100 * v["merged"] / m for v, m in zip(r["classes"].values(), n)], ":", color=cols[d], lw=1.5)
    axs[0].set_title("π0 veto (2 MeV noise): Z→bb removed (solid), signal lost (dashed)", fontsize=10)
    axs[1].set_title("Z→bb partner resolved above t (solid), merged (dotted)", fontsize=10)
    for ax in axs[:2]:
        ax.set_xscale("log"); ax.set_xlabel("soft-photon cutoff t [GeV]"); ax.set_ylabel("candidates [%]"); ax.grid(alpha=0.25)
    axs[0].legend(fontsize=7.5, frameon=False)
    # right: signal cost of the pi0 veto at t = 0.2 GeV per design and noise term (the design-dependent quantity)
    ds = list(cols); w = 0.26
    for i, (nz, al) in enumerate(((2, 1.0), (20, 0.65), (50, 0.35))):
        v = [100 * np.mean([x for k, x in res["configs"][f"{d}|noise{nz}MeV"]["pi0_veto"]["0.2"].items() if k.startswith("signal")])
             for d in ds]
        axs[2].bar(np.arange(len(ds)) + (i - 1) * w, v, w * 0.92, color=[cols[d] for d in ds], alpha=al,
                   edgecolor="white", linewidth=1, label=f"noise {nz} MeV")
    axs[2].set_xticks(range(len(ds))); axs[2].set_xticklabels(ds, rotation=20, fontsize=8)
    axs[2].set_ylabel("signal lost [%] (mean B0, Bs)")
    axs[2].set_title("π0 veto at t = 0.2 GeV: signal cost (Z→bb removed 64–70%)", fontsize=10)
    axs[2].legend(fontsize=7.5, frameon=False, loc="upper right")
    for ax in axs:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(fig_path, dpi=130)
    print("wrote", fig_path)


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("collect")
    c.add_argument("--model-dir", type=Path, required=True)
    c.add_argument("--records", nargs="+", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--workers", type=int, default=16)
    c.add_argument("--max-files", type=int, default=0)
    c.add_argument("--scan", choices=["noise", "angular"], default="noise",
                   help="noise: design x noise 2/20/50 MeV; angular: design x energy-dependent angular term")
    n = sp.add_parser("analyze")
    n.add_argument("--cands", required=True)
    n.add_argument("--out", required=True)
    n.add_argument("--fig")
    a = ap.parse_args()
    collect(a) if a.cmd == "collect" else analyze(a)


if __name__ == "__main__":
    main()
