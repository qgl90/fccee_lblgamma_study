#!/usr/bin/env python3
"""EXPLORATORY prototype (PI 2026-12-06): cluster-based B -> gamma gamma candidates with a pi0/eta cluster mask.

Concept (PI): in a calorimeter every ECAL cluster is a photon candidate a priori, unless it can be masked as a
member of a resolved pi0/eta pair; a merged pi0 cluster IS a photon candidate; neutral hadrons that leave an
ECAL cluster also pass as photons. Truth-level ECAL emulation, not full simulation (full simulation may be
needed to settle the cluster model). Offline, <= 1,000 events per sample, no BDT; compared with the current
Delphes-Photon builder on the same events. Nothing here changes the frozen studies.

Per event and design (config/calo_designs_v1.json + the angular variant, as in gg_pi0_veto_designs.py):
  deposits  final-state MC photons (generatorStatus 1) with |eta| <= 3, and K0L (status 1) with 30% of their
            energy (IDEA card EnergyFraction {130} {0.3 0.7}; K0S/Lambda are decayed by the generator,
            neutrons and other hadrons have no ECAL fraction in the card). Charged particles are not deposits
            (track-matched; overlaps not modelled).
  clusters  design granularity (tower or distance), smeared with the design terms (gg_pi0_veto_designs.py).
  mask      exclusive best pairs (PI choice): clusters above the pi0 cutoff, pairs with m in the design's pi0
            window, taken in order of |m - m_pi0| with each cluster used once; then the same for eta (own cutoff)
            on the remaining clusters. Both clusters of a pair are masked. Windows: docs/data/gg_pi0_veto_designs_20261206.json.
  photons   unmasked clusters with E > 2 GeV (the candidate threshold).
  pairs     m in 4.0-6.5 GeV and both photons in the same thrust hemisphere (thrust from all reco particles),
            as in the Stage 1 builder (b2gammagamma_candidate_builder.h); count in 4.9-5.7 GeV.
Baseline: the Delphes Photon collection with the same pair rules (no mask). Truth labels after building only:
signal = both clusters contain a photon whose parent is the B0/Bs.

Usage: myenv/run python studies/mva/gg_cluster_builder.py --nevents 1000 --out docs/data/gg_cluster_builder_proto_20261206.json
"""
import argparse
import collections
import json
import types
import zlib
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gg_pi0_veto_designs as gd  # noqa: E402

REPO = gd.REPO
XRD = "root://eoslhcb.cern.ch/"
SAMPLES = {
    "bd2gammagamma": XRD + "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/b2gammagamma_v5_calo_100k/stage0/bd2gammagamma/chunks/bd2gammagamma_nev100000_chunk0_IDEA_edm4hep.root",
    "bs2gammagamma": XRD + "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/bsmumugamma/outputs/studies/bs2gammagamma_v5_designs_100k/stage0/bs2gammagamma_phsp/chunks/bs2gammagamma_phsp_nev100000_chunk0_IDEA_edm4hep.root",
    "zbb": "root://eospublic.cern.ch//eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zbb_ecm91/events_000083138.root",
}
SIGNAL_PARENT = {"bd2gammagamma": 511, "bs2gammagamma": 531}
K0L_FRACTION = 0.3
PHOTON_EMIN = 2.0
STORE, WIN = (4.0, 6.5), (4.9, 5.7)
M_PI0, M_ETA = 0.13498, 0.54786
MASKS = [("none", None, None), ("pi0 0.1 + eta 0.5", 0.1, 0.5), ("pi0 0.2 + eta 1.0", 0.2, 1.0), ("pi0 0.5 + eta 1.0", 0.5, 1.0),
         ("pi0 0.2 only", 0.2, None)]
R = "ReconstructedParticles/ReconstructedParticles."
MCB = {k: f"Particle/Particle.{v}" for k, v in gd.MC.items()}


def thrust_axis(p):
    """Thrust axis of momenta p (n, 3): iterate T <- sum sign(p.T) p from the leading momenta."""
    if len(p) < 2:
        return np.array([0.0, 0.0, 1.0])
    best, tbest = None, -1.0
    norm = np.linalg.norm(p, axis=1).sum()
    for i in np.argsort(-np.linalg.norm(p, axis=1))[:6]:
        t = p[i] / np.linalg.norm(p[i])
        for _ in range(20):
            s = np.sign(p @ t); s[s == 0] = 1
            tn = (s[:, None] * p).sum(0); tn /= np.linalg.norm(tn)
            if np.allclose(tn, t):
                break
            t = tn
        v = np.abs(p @ t).sum() / norm
        if v > tbest:
            best, tbest = t, v
    return best


def mass(e1, u1, e2, u2):
    return np.sqrt(np.maximum(2 * e1 * e2 * (1 - u1 @ u2.T if u2.ndim > 1 else 1 - u1 @ u2), 0))


def pairs(E, U, T, sel):
    """Candidate pairs among indices sel: m in STORE and same thrust hemisphere."""
    out = []
    idx = np.flatnonzero(sel)
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            i, j = idx[a], idx[b]
            if np.sign(U[i] @ T) != np.sign(U[j] @ T):
                continue
            m = float(np.sqrt(max(2 * E[i] * E[j] * (1 - U[i] @ U[j]), 0)))
            if STORE[0] < m < STORE[1]:
                out.append((i, j, m))
    return out


def mask_clusters(E, U, wins, t_pi0, t_eta):
    """Exclusive best-pair pi0 then eta mask; returns masked flags and the (i, j, kind) pairs."""
    masked = np.zeros(len(E), bool); made = []
    for kind, t, mref, w in (("pi0", t_pi0, M_PI0, wins["pi0"]), ("eta", t_eta, M_ETA, wins["eta"])):
        if t is None:
            continue
        idx = np.flatnonzero((E > t) & ~masked)
        if len(idx) < 2:
            continue
        uu = U[idx]; ee = E[idx]
        m = np.sqrt(np.maximum(2 * np.outer(ee, ee) * (1 - uu @ uu.T), 0))
        a, b = np.triu_indices(len(idx), 1)
        mm = m[a, b]
        ok = (mm > w[0]) & (mm < w[1])
        order = np.argsort(np.abs(mm[ok] - mref))
        used = set()
        for k in order:
            i, j = idx[a[ok][k]], idx[b[ok][k]]
            if i in used or j in used:
                continue
            used.update((i, j)); masked[i] = masked[j] = True; made.append((i, j, kind))
    return masked, made


def run_sample(name, path, nev, cfgs, wins):
    t = uproot.open(path)["events"]
    n = min(nev, t.num_entries)
    cols = dict(MCB); cols.update({"par": "Particle#0/Particle#0.index", "ph": "Photon#0/Photon#0.index",
                                   "arec": "MCRecoAssociations#0/MCRecoAssociations#0.index",
                                   "asim": "MCRecoAssociations#1/MCRecoAssociations#1.index",
                                   "re": R + "energy", "rpx": R + "momentum.x", "rpy": R + "momentum.y", "rpz": R + "momentum.z"})
    A = t.arrays(list(cols.values()), entry_stop=n, how=dict)
    A = {k: A[v] for k, v in cols.items()}
    res = {c["label"]: {m[0]: collections.Counter() for m in MASKS} for c in cfgs}
    res["delphes_photons"] = {"none": collections.Counter()}
    spdg = SIGNAL_PARENT.get(name)
    for ev in range(n):
        d = {k: np.asarray(v[ev]) for k, v in A.items()}
        rp = np.stack([d["rpx"], d["rpy"], d["rpz"]], 1).astype(float)
        T = thrust_axis(rp)
        parent = np.array([d["par"][d["pb"][m]] if d["pe"][m] > d["pb"][m] else -1 for m in range(len(d["pdg"]))])
        ppdg = np.array([abs(d["pdg"][p]) if p >= 0 else 0 for p in parent])
        is_sig_ph = (d["pdg"] == 22) & (ppdg == spdg) if spdg else np.zeros(len(d["pdg"]), bool)
        # ---- Delphes baseline
        ph = d["ph"]
        E = d["re"][ph].astype(float); U = rp[ph] / np.maximum(np.linalg.norm(rp[ph], axis=1, keepdims=True), 1e-9)
        links = collections.defaultdict(list)
        for r_, s_ in zip(d["arec"], d["asim"]):
            links[int(r_)].append(int(s_))
        sigflag = np.array([any(is_sig_ph[s] for s in links.get(int(r_), [])) for r_ in ph], bool)
        cnt = res["delphes_photons"]["none"]; cnt["events"] += 1
        pp = pairs(E, U, T, E > PHOTON_EMIN)
        inw = [(i, j, m) for i, j, m in pp if WIN[0] < m < WIN[1]]
        cnt["cand_store"] += len(pp); cnt["cand_window"] += len(inw)
        nsig = int(sum(bool(sigflag[i] and sigflag[j]) for i, j, _ in inw))
        cnt["signal_cand_window"] += nsig; cnt["events_with_signal_window"] += int(nsig > 0)
        # ---- emulated deposits
        pt = np.hypot(d["px"], d["py"])
        with np.errstate(divide="ignore", invalid="ignore"):
            eta = np.arcsinh(d["pz"] / pt)
        acc = (pt > 0) & (np.abs(eta) <= gd.ETA_MAX) & (d["st"] == 1)
        sel_g = acc & (d["pdg"] == 22); sel_k = acc & (np.abs(d["pdg"]) == 130)
        mcidx = np.concatenate([np.flatnonzero(sel_g), np.flatnonzero(sel_k)])
        frac = np.concatenate([np.ones(sel_g.sum()), np.full(sel_k.sum(), K0L_FRACTION)])
        dep = types.SimpleNamespace()
        dep.px, dep.py, dep.pz = (d[k][mcidx].astype(float) * frac for k in ("px", "py", "pz"))
        dep.e = np.sqrt(dep.px ** 2 + dep.py ** 2 + dep.pz ** 2)
        dep.eta, dep.phi = eta[mcidx], np.arctan2(dep.py, dep.px)
        dep.x = gd.impact(dep.px, dep.py, dep.pz, *(d[k][mcidx].astype(float) for k in ("vx", "vy", "vz")))
        kind = np.where(np.abs(d["pdg"][mcidx]) == 130, "K0L", np.where(np.isin(ppdg[mcidx], (111, 221)), "pi0/eta", "other photon"))
        sig_dep = is_sig_ph[mcidx]
        par_dep = parent[mcidx]
        tag = zlib.crc32(f"{name}:{ev}".encode())
        for ic, c in enumerate(cfgs):
            if len(dep.e) == 0:
                continue
            lab, seeds = gd.EventPhotons.cluster(dep, c)
            Ec, Uc = gd.EventPhotons.smear(dep, lab, seeds, c, np.random.default_rng([tag, ic]))
            ncl = len(seeds)
            csig = np.zeros(ncl, bool); np.logical_or.at(csig, lab, sig_dep)
            # cluster composition: merged pi0 (two photons of one pi0/eta), K0L, other
            merged = np.zeros(ncl, bool); hask = np.zeros(ncl, bool)
            np.logical_or.at(hask, lab, kind == "K0L")
            pe = collections.defaultdict(set)
            for i_, (l_, p_, k_) in enumerate(zip(lab, par_dep, kind)):
                if k_ == "pi0/eta":
                    pe[(l_, p_)].add(i_)
            for (l_, p_), s_ in pe.items():
                if len(s_) >= 2:
                    merged[l_] = True
            for mname, tp, te in MASKS:
                cnt = res[c["label"]][mname]; cnt["events"] += 1
                masked = np.zeros(ncl, bool)
                if tp is not None:
                    masked, made = mask_clusters(Ec, Uc, wins[c["label"]], tp, te)
                    cnt["masked_clusters_above_2gev"] += int((masked & (Ec > PHOTON_EMIN)).sum())
                    cnt["signal_photons_masked"] += int((masked & csig).sum())
                photon = (Ec > PHOTON_EMIN) & ~masked
                pp = pairs(Ec, Uc, T, photon)
                inw = [(i, j, m) for i, j, m in pp if WIN[0] < m < WIN[1]]
                cnt["cand_store"] += len(pp); cnt["cand_window"] += len(inw)
                nsig = int(sum(bool(csig[i] and csig[j]) for i, j, _ in inw))
                cnt["signal_cand_window"] += nsig; cnt["events_with_signal_window"] += int(nsig > 0)
                for i, j, _ in inw:
                    if csig[i] and csig[j]:
                        continue
                    for k_ in (i, j):
                        cnt["bkg_photon_merged_pi0"] += int(merged[k_]); cnt["bkg_photon_with_K0L"] += int(hask[k_])
                        cnt["bkg_photons"] += 1
    return {k: {m: dict(v) for m, v in r.items()} for k, r in res.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nevents", type=int, default=1000)
    ap.add_argument("--angular", default="card", help="'card': card formulas where they exist, else a2; or a0.8/a2/a4")
    ap.add_argument("--windows", default=str(REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    assert a.nevents <= 1000, "development rule: <= 1,000 events per sample unless the PI asks"
    allc = {c["label"]: c for c in gd.configs("angular")}
    cfgs = []
    for d in gd.DESIGNS:
        cands = [c for c in allc.values() if c["design"] == d]
        if d == "idea_delphes":
            cfgs.append(cands[0]); continue
        want = gd.ANG_CARD[d][0] if (a.angular == "card" and d in gd.ANG_CARD) else ("a2" if a.angular == "card" else a.angular)
        cfgs.append(next(c for c in cands if c["variant"] == want))
    wj = json.loads(Path(a.windows).read_text())["configs"]
    # windows of the same configuration; fallback (test only) to the design's noise-scan windows
    wins = {c["label"]: (wj.get(c["label"]) or wj[f"{c['design']}|noise2MeV"])["windows_gev"] for c in cfgs}
    out = {"exploratory": True, "nevents_per_sample": a.nevents, "angular": a.angular, "windows_from": a.windows,
           "configs": {c["label"]: {k: c[k] for k in ("design", "variant", "stochastic", "constant", "electronics", "angular",
                                                     "merge_mode", "merge_size") if k in c} | {k: c[k] for k in ("ang_a", "ang_b", "ang_c") if k in c}
                       for c in cfgs},
           "windows": wins, "masks": MASKS, "k0l_fraction": K0L_FRACTION, "samples": {}, "notes": __doc__.split("Usage")[0]}
    for name, path in SAMPLES.items():
        out["samples"][name] = {"input": path, "results": run_sample(name, path, a.nevents, cfgs, wins)}
        r = out["samples"][name]["results"]
        print(name, "delphes:", r["delphes_photons"]["none"])
        for lab in wins:
            print(f"  {lab:32s}", {m: (v.get("cand_window", 0), v.get("signal_cand_window", 0), v.get("events_with_signal_window", 0))
                                    for m, v in r[lab].items()})
    Path(a.out).write_text(json.dumps(out, indent=1, default=str) + "\n")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
