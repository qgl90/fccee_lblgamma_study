#!/usr/bin/env python3
"""ROUGH first look (PI 2026-12-07): reconstructability efficiency and expected Tera-Z signal per q^2 bin
for B0 -> pi0 l l and B+ -> pi+ l l (l = mu, e), from the 1k Stage 0 pilots (b2pill_pilot).

No candidate builder and no selection yet: a generated signal decay counts as "reconstructable" if
  - both leptons are linked (MCRecoAssociations) to a reco particle in the Delphes Muon / Electron collection,
  - B+: the pi+ is linked to a charged reco particle;
  - B0: the pi0 -> gamma gamma photons are linked to type-22 reco neutrals, either both to one cluster (merged)
    or to two clusters with the softer one above the cutoff t (resolved, t scanned); Dalitz pi0 fail;
and the reco B mass (leptons + pi) falls in 4.9-5.6 GeV (reported separately).
This is an upper bound on the selection efficiency (no vertexing, no BDT, no backgrounds). Delphes has no
electron bremsstrahlung: the ee numbers are the optimistic limit.

True q^2 = (p_B - p_pi)^2 (before FSR). Expected yield per bin = N_B x B_SM(bin) x efficiency(bin), with
N_B = N_Z B_Zbb 2 f_q (both charges) and B_SM(bin) = total SM rate x the bin fraction of the BTOSLLBALL sample;
the lattice partial rates (arXiv:1507.01618 Table 4) are printed alongside as a check. Lepton universality
(R = 1) is assumed for the ee rate. Inputs: config/b2pill_reference.json, config/radiative_bf_reference.json.

Usage: myenv/run python studies/b2pill/truth_acceptance.py --out docs/data/b2pill_truth_acceptance_20261207.json \
          --fig studies/b2pill/figures/b2pill_truth_acceptance.png
"""
import argparse
import glob
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
XRD = "root://eoslhcb.cern.ch/"
BASE = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/b2pill_pilot/stage0"
SAMPLES = {"bd2pi0mumu": (511, 13), "bd2pi0ee": (511, 11), "bu2pimumu": (521, 13), "bu2piee": (521, 11)}
MODELS = ["phsp", "ball"]
BINS = [(0.1, 1.1), (1.1, 6.0), (6.0, 8.0), (11.0, 12.5), (15.0, 22.0), (None, 30.0)]
CUTOFFS = [0.1, 0.2, 0.5, 1.0, 2.0]
MB = {511: 5.27966, 521: 5.27934}
BR = {"mc": "Particle/Particle.", "rec": "ReconstructedParticles/ReconstructedParticles."}


def qmin(lep):
    return (2 * (0.10566 if lep == 13 else 0.000511)) ** 2


def read(path):
    t = uproot.open(XRD + path)["events"]
    cols = {"pdg": BR["mc"] + "PDG", "px": BR["mc"] + "momentum.x", "py": BR["mc"] + "momentum.y", "pz": BR["mc"] + "momentum.z",
            "m": BR["mc"] + "mass", "db": BR["mc"] + "daughters_begin", "de": BR["mc"] + "daughters_end",
            "dau": "Particle#1/Particle#1.index", "re": BR["rec"] + "energy", "rpx": BR["rec"] + "momentum.x",
            "rpy": BR["rec"] + "momentum.y", "rpz": BR["rec"] + "momentum.z", "rq": BR["rec"] + "charge", "rt": BR["rec"] + "type",
            "arec": "MCRecoAssociations#0/MCRecoAssociations#0.index", "asim": "MCRecoAssociations#1/MCRecoAssociations#1.index",
            "mu": "Muon#0/Muon#0.index", "el": "Electron#0/Electron#0.index"}
    a = t.arrays(list(cols.values()), how=dict)
    return {k: a[v] for k, v in cols.items()}, t.num_entries


def p4(px, py, pz, m):
    return np.array([np.sqrt(px * px + py * py + pz * pz + m * m), px, py, pz])


def minv2(v):
    return v[0] ** 2 - v[1] ** 2 - v[2] ** 2 - v[3] ** 2


def analyse(sample, model):
    bpdg, lep = SAMPLES[sample]
    files = sorted(glob.glob(f"{BASE}/{sample}_{model}/chunks/*.root"))
    rows, ngen = [], 0
    for f in files:
        A, n = read(f)
        for ev in range(n):
            d = {k: np.asarray(v[ev]) for k, v in A.items()}
            pdg = d["pdg"]
            dau = lambda i: list(d["dau"][d["db"][i]:d["de"][i]])  # noqa: E731
            sig = None
            for i in np.flatnonzero(np.abs(pdg) == bpdg):
                ds = dau(i); ap = sorted(abs(pdg[j]) for j in ds if abs(pdg[j]) != 22)
                if ap == sorted([lep, lep, 111 if bpdg == 511 else 211]):
                    sig = i; break
            if sig is None:
                continue
            ngen += 1
            ds = dau(sig)
            ls = [j for j in ds if abs(pdg[j]) == lep]
            pi = next(j for j in ds if abs(pdg[j]) in (111, 211))
            pB = p4(d["px"][sig], d["py"][sig], d["pz"][sig], d["m"][sig]); pP = p4(d["px"][pi], d["py"][pi], d["pz"][pi], d["m"][pi])
            q2 = float(minv2(pB - pP))
            links = {}
            for r, s in zip(d["arec"], d["asim"]):
                links.setdefault(int(s), []).append(int(r))
            coll = set((d["mu"] if lep == 13 else d["el"]).tolist())
            lep_rec = [next((r for r in links.get(int(j), []) if r in coll), -1) for j in ls]
            row = {"q2": q2, "lep_ok": all(r >= 0 for r in lep_rec)}
            recs = list(lep_rec)
            if bpdg == 521:
                pr = next((r for r in links.get(int(pi), []) if d["rq"][r] != 0), -1)
                row["pi_class"] = "track" if pr >= 0 else "lost"; row["soft_e"] = 99.0
                recs.append(pr)
            else:
                gs = dau(pi)
                if len(gs) != 2 or any(pdg[g] != 22 for g in gs):
                    row["pi_class"] = "Dalitz"; row["soft_e"] = -1.0
                else:
                    rg = [next((r for r in links.get(int(g), []) if d["rq"][r] == 0 and d["rt"][r] == 22), -1) for g in gs]
                    if min(rg) < 0:
                        row["pi_class"] = "photon not reco"; row["soft_e"] = -1.0
                    elif rg[0] == rg[1]:
                        row["pi_class"] = "merged"; row["soft_e"] = 99.0; recs.append(rg[0])
                    else:
                        row["pi_class"] = "resolved"; row["soft_e"] = float(min(d["re"][rg[0]], d["re"][rg[1]])); recs += rg
            if row["lep_ok"] and min(recs) >= 0:
                v = sum(np.array([d["re"][r], d["rpx"][r], d["rpy"][r], d["rpz"][r]]) for r in set(recs))
                row["m_reco"] = float(np.sqrt(max(minv2(v), 0)))
            else:
                row["m_reco"] = -1.0
            rows.append(row)
    return rows, ngen, len(files)


def eff(rows, lo, hi, t):
    sel = [r for r in rows if lo <= r["q2"] < hi]
    if not sel:
        return 0, 0.0, 0.0
    ok = [r["lep_ok"] and r["pi_class"] in ("track", "merged", "resolved") and r["soft_e"] > t for r in sel]
    okm = [o and 4.9 < r["m_reco"] < 5.6 for o, r in zip(ok, sel)]
    return len(sel), float(np.mean(ok)), float(np.mean(okm))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--fig")
    a = ap.parse_args()
    ref = json.loads((REPO / "config/b2pill_reference.json").read_text())
    rr = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    nb = rr["N_Z"] * rr["B_Zbb"] * rr["two_b_hadrons"] * rr["f_d"]["value"]  # f_u = f_d assumed
    bf_tot = {521: ref["theory"]["Bu_pimumu_SM"]["value"], 511: ref["theory"]["Bu_pimumu_SM"]["value"] * ref["theory"]["B0_over_Bu_factor"]["value"]}
    res = {"inputs": BASE, "n_b_per_species": nb, "bf_total_sm": {str(k): v for k, v in bf_tot.items()}, "cutoffs_gev": CUTOFFS,
           "lattice_partial_Bu_1e-9": ref["theory"]["Bu_pill_partial_SM_1e-9"], "samples": {}, "notes": __doc__.split("Usage")[0]}
    for s, (bpdg, lep) in SAMPLES.items():
        for model in MODELS:
            rows, ngen, nf = analyse(s, model)
            ball = model == "ball"
            r = {"files": nf, "generated_decays": ngen, "pi_class": {}, "bins": {}}
            for c in ("track", "merged", "resolved", "Dalitz", "photon not reco", "lost"):
                n = sum(x["pi_class"] == c for x in rows)
                if n:
                    r["pi_class"][c] = n
            lep_eff = float(np.mean([x["lep_ok"] for x in rows])) if rows else 0.0
            r["lepton_pair_reco_eff"] = lep_eff
            for lo, hi in BINS:
                lo_ = qmin(lep) if lo is None else lo
                key = f"[{lo_:.3g},{hi:g}]"
                n, e_by_t, em_by_t = len([x for x in rows if lo_ <= x["q2"] < hi]), {}, {}
                for t in CUTOFFS:
                    _, e1, e2 = eff(rows, lo_, hi, t if bpdg == 511 else -2)
                    e_by_t[str(t)], em_by_t[str(t)] = e1, e2
                frac = n / max(1, ngen)
                b = {"generated": n, "fraction_of_decays": frac, "eff_reco": e_by_t, "eff_reco_mass": em_by_t}
                if ball:
                    b["bf_sm_bin"] = bf_tot[bpdg] * frac
                    b["expected_teraz_t0p2"] = nb * b["bf_sm_bin"] * em_by_t["0.2"]
                    b["expected_teraz_t0p2_stat_rel"] = 1 / np.sqrt(max(b["expected_teraz_t0p2"], 1e-9))
                r["bins"][key] = b
            m = [x["m_reco"] for x in rows if x["m_reco"] > 0 and (x["pi_class"] == "track" or x["soft_e"] > 0.2)]
            if m:
                q1, q2_, q3 = np.quantile(m, [0.25, 0.5, 0.75])
                r["m_reco_median_mev"], r["m_reco_width_mev"] = 1000 * q2_, 1000 * (q3 - q1) / 1.35
            res["samples"][f"{s}_{model}"] = r
            print(f"{s}_{model}: {ngen} decays, lepton pair reco {lep_eff:.2f}, pi {r['pi_class']}, "
                  f"m width {r.get('m_reco_width_mev', 0):.0f} MeV")
            for k, b in r["bins"].items():
                extra = f" | B_SM {b['bf_sm_bin']:.2e}, N(TeraZ, t=0.2) {b['expected_teraz_t0p2']:.0f}" if ball else ""
                print(f"   q2 {k:12s} n={b['generated']:4d} eff(t=0.2) {b['eff_reco']['0.2']:.2f}, +mass {b['eff_reco_mass']['0.2']:.2f}{extra}")
    # R(pi0) statistical precision per bin (Ball model, t = 0.2), background-free
    res["R_stat_precision_bkgfree_t0p2"] = {}
    for pre in ("bd2pi0", "bu2pi"):
        mm, ee = res["samples"][f"{pre}mumu_ball"]["bins"], res["samples"][f"{pre}ee_ball"]["bins"]
        out = {}
        for (km, bm), (ke, be) in zip(mm.items(), ee.items()):
            nm, ne = bm["expected_teraz_t0p2"], be["expected_teraz_t0p2"]
            out[km] = {"N_mumu": nm, "N_ee": ne, "rel": float(np.sqrt(1 / max(nm, 1e-9) + 1 / max(ne, 1e-9)))}
        res["R_stat_precision_bkgfree_t0p2"]["R(pi0)" if pre == "bd2pi0" else "R(pi+)"] = out
    print(json.dumps(res["R_stat_precision_bkgfree_t0p2"], indent=1))
    Path(a.out).write_text(json.dumps(res, indent=1, default=float) + "\n")
    if a.fig:
        plot(res, a.fig)


def plot(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6))
    cols = {"bd2pi0mumu": "#257de0", "bd2pi0ee": "#f47230", "bu2pimumu": "#00b894", "bu2piee": "#7b5ea7"}
    names = {"bd2pi0mumu": "B0→π0μμ", "bd2pi0ee": "B0→π0ee", "bu2pimumu": "B⁺→π⁺μμ", "bu2piee": "B⁺→π⁺ee"}
    keys = [k for k in res["samples"]["bd2pi0mumu_ball"]["bins"] if not k.endswith(",30]")]
    x = np.arange(len(keys)); w = 0.2
    for i, s in enumerate(cols):
        b = res["samples"][f"{s}_ball"]["bins"]
        bk = [k for k in b if not k.endswith(",30]")]
        axs[0].bar(x + (i - 1.5) * w, [100 * b[k]["eff_reco_mass"]["0.2"] for k in bk], w * 0.9, color=cols[s], label=names[s],
                   edgecolor="white", linewidth=1)
        axs[1].bar(x + (i - 1.5) * w, [b[k]["expected_teraz_t0p2"] for k in bk], w * 0.9, color=cols[s], label=names[s],
                   edgecolor="white", linewidth=1)
    labels = [k.replace("[0.0447,", "[4m²μ,").replace("[1.04e-06,", "[4m²e,") for k in keys]
    for ax, yl, tt in ((axs[0], "reconstructable [%]", "Reconstructable fraction (π0 partner cutoff 0.2 GeV, 4.9–5.6 GeV)"),
                       (axs[1], "expected decays at Tera-Z", "Expected reconstructable signal at Tera-Z (SM, BTOSLLBALL q² shape)")):
        ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8); ax.set_xlabel("q² bin [GeV²]"); ax.set_ylabel(yl)
        ax.set_title(tt, fontsize=10)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylim(0, 100); axs[0].legend(fontsize=8, frameon=False, ncol=4, loc="upper center")
    fig.tight_layout(); fig.savefig(path, dpi=130)
    print("wrote", path)


if __name__ == "__main__":
    main()
