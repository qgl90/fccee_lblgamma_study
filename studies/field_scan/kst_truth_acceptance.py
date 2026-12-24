"""B0 -> K*0(K pi) gamma: truth-to-reconstruction acceptance per detector setup (Stage 0 EDM4hep, 1k events).

Diagnostic for the K* gamma efficiency drop with the upstream IDEA card (docs/DELPHES_SETUPS_REVIEW_2026-12-05.md).
Per generated event, cumulative:
  signal     a B0/anti-B0 -> K*0 gamma with K*0 -> K pi in the MC record, exactly two daughters at each step
             (decays with an extra PHOTOS photon are not counted: a subset of the generated events)
  k_track    the MC kaon has an associated reco particle that is charged and has a track
  pi_track   same for the MC pion
  g_reco     the MC photon has an associated reco particle (any type)
  g_photon   that reco particle is in the Delphes Photon collection (the photon list the builder uses)
Also: MC kinematics of lost daughters (p, |cos theta|), the production radius of the K/pi (MC vertex),
and the photon energy of the not-selected photons. Truth is diagnostic only.

Usage: myenv/bin/python studies/field_scan/kst_truth_acceptance.py [--out <json>]
"""
import argparse
import json

import awkward as ak
import numpy as np
import uproot

FILES = {
    "s0_original": "root://eoslhcb.cern.ch//eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bkstgamma_v5_calo_100k/stage0/bd2kstgamma/chunks/bd2kstgamma_nev100000_chunk0_IDEA_edm4hep.root",
    "s3_new_idea": "outputs/studies/delphes_setups_kst/stage0/s3_new_idea/chunks/s3_new_idea_nev1000_chunk0_IDEA_edm4hep.root",
    "s4_new_alfa": "outputs/studies/delphes_setups_kst/stage0/s4_new_alfa/chunks/s4_new_alfa_nev1000_chunk0_IDEA_edm4hep.root",
}
N = 1000
STEPS = ["signal", "k_track", "pi_track", "g_reco", "g_photon"]


def analyse(path):
    t = uproot.open(path)["events"]
    br = {"pdg": "Particle/Particle.PDG", "db": "Particle/Particle.daughters_begin", "de": "Particle/Particle.daughters_end",
          "px": "Particle/Particle.momentum.x", "py": "Particle/Particle.momentum.y", "pz": "Particle/Particle.momentum.z",
          "vx": "Particle/Particle.vertex.x", "vy": "Particle/Particle.vertex.y",
          "dau": "Particle#1/Particle#1.index",
          "rch": "ReconstructedParticles/ReconstructedParticles.charge",
          "rtb": "ReconstructedParticles/ReconstructedParticles.tracks_begin",
          "rte": "ReconstructedParticles/ReconstructedParticles.tracks_end",
          "re": "ReconstructedParticles/ReconstructedParticles.energy",
          "arec": "MCRecoAssociations#0/MCRecoAssociations#0.index",
          "asim": "MCRecoAssociations#1/MCRecoAssociations#1.index",
          "ph": "Photon#0/Photon#0.index"}
    a = t.arrays(list(br.values()), entry_stop=N, how=dict)
    a = {k: ak.to_list(a[v]) for k, v in br.items()}
    cnt = {s: 0 for s in STEPS}
    lost = {"k": [], "pi": [], "g_not_photon_E": [], "g_not_reco_p": []}
    for i in range(len(a["pdg"])):
        pdg, db, de, dau = a["pdg"][i], a["db"][i], a["de"][i], a["dau"][i]
        kids = lambda j: dau[db[j]:de[j]]  # noqa: E731
        sig = None
        for j, p in enumerate(pdg):
            if abs(p) != 511:
                continue
            ks = kids(j)
            kst = [x for x in ks if abs(pdg[x]) == 313]
            gam = [x for x in ks if pdg[x] == 22]
            if len(ks) == 2 and kst and gam:
                kk = kids(kst[0])
                K = [x for x in kk if abs(pdg[x]) == 321]
                P = [x for x in kk if abs(pdg[x]) == 211]
                if len(kk) == 2 and K and P:
                    sig = (K[0], P[0], gam[0])
                    break
        if sig is None:
            continue
        cnt["signal"] += 1
        reco_of = {}
        for r, s in zip(a["arec"][i], a["asim"][i]):
            reco_of.setdefault(s, []).append(r)

        def has_track(m):
            return any(a["rch"][i][r] != 0 and a["rtb"][i][r] < a["rte"][i][r] for r in reco_of.get(m, []))

        def kin(m):
            p = np.array([a["px"][i][m], a["py"][i][m], a["pz"][i][m]])
            return {"p": float(np.linalg.norm(p)), "abscos": float(abs(p[2]) / max(1e-9, np.linalg.norm(p))),
                    "r_mm": float(np.hypot(a["vx"][i][m], a["vy"][i][m]))}
        K, P, G = sig
        ok_k, ok_p = has_track(K), has_track(P)
        if not ok_k:
            lost["k"].append(kin(K))
        if not ok_p:
            lost["pi"].append(kin(P))
        if not ok_k:
            continue
        cnt["k_track"] += 1
        if not ok_p:
            continue
        cnt["pi_track"] += 1
        greco = reco_of.get(G, [])
        if not greco:
            lost["g_not_reco_p"].append(kin(G)["p"])
            continue
        cnt["g_reco"] += 1
        if not any(r in a["ph"][i] for r in greco):
            lost["g_not_photon_E"].append(max(a["re"][i][r] for r in greco))
            continue
        cnt["g_photon"] += 1
    q = lambda v: [float(x) for x in np.percentile(v, [16, 50, 84])] if len(v) else None  # noqa: E731
    return {"events": len(a["pdg"]), "cumulative": cnt,
            "lost_k": {"n": len(lost["k"]), "p_q16_50_84": q([x["p"] for x in lost["k"]]),
                       "abscos_q": q([x["abscos"] for x in lost["k"]])},
            "lost_pi": {"n": len(lost["pi"]), "p_q16_50_84": q([x["p"] for x in lost["pi"]]),
                        "abscos_q": q([x["abscos"] for x in lost["pi"]])},
            "photon_not_reco_p_q": q(lost["g_not_reco_p"]),
            "photon_not_in_Photon_E_q": q(lost["g_not_photon_E"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/tmp/rquaglia@cern.ch/fcc_bdt_20261205/kst_truth_acceptance.json")
    a = ap.parse_args()
    res = {s: analyse(f) for s, f in FILES.items()}
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"{'step':12s} " + " | ".join(f"{s:>14s}" for s in res))
    for st in STEPS:
        print(f"{st:12s} " + " | ".join(f"{r['cumulative'][st]:14d}" for r in res.values()))
    for k in ("lost_k", "lost_pi"):
        print(k, {s: (r[k]["n"], r[k]["p_q16_50_84"], r[k]["abscos_q"]) for s, r in res.items()})
    print("photon not reco p:", {s: r["photon_not_reco_p_q"] for s, r in res.items()})
    print("photon not in Photon E:", {s: r["photon_not_in_Photon_E_q"] for s, r in res.items()})


if __name__ == "__main__":
    main()
