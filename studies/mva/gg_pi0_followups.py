#!/usr/bin/env python3
"""B -> gamma gamma Zbb fakes: pi0-topology follow-ups from the gg_pi0_records.py truth records.

Inputs: record parquet files (merged shards) of
  --high  BDT > 0.4, all slice test-split + soft-cut files (high statistics)
  --nocut no BDT cut, first 20 slice files, test split (pre-BDT check)
Analyses (all per calorimeter design; candidate in the design's emulated mass window):
  1. classes at the nominal 2 GeV partner threshold (supersedes gg_design_breakdown_cut0p4_20261206.json);
  2. partner (veto) threshold scan: the photon candidates keep the 2 GeV threshold, the pi0/eta partner
     counts as resolved (vetoable) above t;
  3. origin of photons with no linked MC photon, and of "direct" photons (parent not pi0/eta);
  4. unrelated overlap: stored nmerged(photon 1) >= 2 while its own pi0/eta partner is not merged;
  5. classes vs BDT cut (pre-BDT records).
Per photon: not a photon | direct (parent not pi0/eta) | Dalitz (no partner photon) | merged |
lost (partner below t) | partner not reconstructed (above t, no Delphes reco link) | resolved.
Candidate class priority: resolved > merged > lost > partner not reconstructed > Dalitz > direct > not a photon.
"Resolved" is an upper bound on what a pi0/eta veto removes (veto window and random-veto signal loss not applied).

Usage: myenv/bin/python studies/mva/gg_pi0_followups.py --high <dir>/cut0p4_s*.parquet --nocut <dir>/nocut_s*.parquet \
          --out docs/data/gg_pi0_followups_20261206.json --fig studies/mva/figures/gg_pi0_followups.png
"""
import argparse
import collections
import json
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DESIGNS = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
THRESHOLDS = [0.1, 0.2, 0.3, 0.5, 1.0, 2.0]
CUTS = [-1.0, 0.05, 0.4, 0.9]
CLASSES = ["resolved", "merged", "lost", "partner not reconstructed", "Dalitz", "direct", "not a photon"]
PDG = {111: "pi0", 221: "eta", 223: "omega", 331: "eta'", 333: "phi", 113: "rho0", 313: "K*0", 323: "K*+",
       511: "B0", 521: "B+", 531: "Bs", 513: "B*0", 523: "B*+", 533: "Bs*", 5122: "Lb", 5: "b quark", 4: "c quark",
       11: "e", 13: "mu", 22: "gamma", 211: "pi+", 321: "K+", 2212: "p", 2112: "n", 130: "K0L", 310: "K0S",
       3122: "Lambda", 3212: "Sigma0", 413: "D*+", 423: "D*0", 433: "Ds*", 0: "none"}


def name(p):
    return PDG.get(int(p), str(int(p)))


def photon_class(df, k, d, t):
    nl, par = df[f"p{k}_nlink"].to_numpy(), df[f"p{k}_parent"].to_numpy()
    sib_e, sib_reco = df[f"p{k}_sib_e"].to_numpy(), df[f"p{k}_sib_reco"].to_numpy()
    mg = df[f"p{k}_merged_{d}"].to_numpy()
    out = np.full(len(df), "resolved", dtype=object)
    pz = np.isin(par, (111, 221))
    out[(sib_reco == 0) & (sib_e >= t)] = "partner not reconstructed"
    out[sib_e < t] = "lost"
    out[mg] = "merged"
    out[pz & (sib_e < 0)] = "Dalitz"
    out[(nl > 0) & ~pz] = "direct"
    out[nl == 0] = "not a photon"
    return out


def cand_class(c1, c2):
    out = np.full(len(c1), "not a photon", dtype=object)
    for c in reversed(CLASSES):
        out[(c1 == c) | (c2 == c)] = c
    return out


def table(df, d, t):
    w = df[(df[f"mass_{d}"] > 4.9) & (df[f"mass_{d}"] < 5.7)]
    cc = cand_class(photon_class(w, 1, d, t), photon_class(w, 2, d, t))
    c = collections.Counter(cc)
    return {"candidates": int(len(w)), "classes": {k: int(c.get(k, 0)) for k in CLASSES}}, w, cc


def load(paths):
    dfs, metas = [], []
    for p in paths:
        dfs.append(pd.read_parquet(p))
        metas.append(json.loads(Path(str(p) + ".meta.json").read_text()))
    eff = sum(m["effective_zbb_events"] for m in metas)
    emap = collections.Counter()
    for m in metas:
        emap.update(m.get("entry_map", {}))
    return pd.concat(dfs, ignore_index=True), eff, dict(emap), metas[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--high", nargs="+", required=True)
    ap.add_argument("--nocut", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--fig")
    a = ap.parse_args()
    ref = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    val = lambda x: float(x["value"] if isinstance(x, dict) else x)  # noqa: E731
    n_zbb = val(ref["N_Z"]) * val(ref["B_Zbb"])
    hi, eff_hi, map_hi, meta_hi = load(a.high)
    nc, eff_nc, map_nc, meta_nc = load(a.nocut)
    hi = hi[hi.score > 0.4]
    res = {"inputs": {"high": {"files": len(a.high), "records": int(len(hi)), "effective_zbb_events": eff_hi,
                               "entry_map": map_hi, "cut": 0.4, "model_dir": meta_hi["model_dir"]},
                      "nocut": {"records": int(len(nc)), "effective_zbb_events": eff_nc, "entry_map": map_nc,
                                "slice_files": meta_nc["slice_files"]}},
           "window_gev": [4.9, 5.7], "n_zbb_reference": n_zbb, "classes_order": CLASSES,
           "nominal_2gev": {}, "threshold_scan": {}, "bdt_cut_scan": {}, "origin": {}, "unrelated_overlap": {}}
    scale = n_zbb / eff_hi
    for d in DESIGNS:
        tb, w, cc = table(hi, d, 2.0)
        tb["expected_zbb"] = {k: v * scale for k, v in tb["classes"].items()}
        res["nominal_2gev"][d] = tb
        res["threshold_scan"][d] = {str(t): table(hi, d, t)[0]["classes"] for t in THRESHOLDS}
        res["bdt_cut_scan"][d] = {str(c): table(nc[nc.score > c], d, 2.0)[0] for c in CUTS}
        # unrelated overlap: photon 1 stored merged, but not with its own partner
        ov = (w[f"nmerged1_{d}"].to_numpy() >= 2) & ~w[f"p1_merged_{d}"].to_numpy()
        res["unrelated_overlap"][d] = {"photon1_stored_merged": int((w[f"nmerged1_{d}"] >= 2).sum()),
                                       "of_which_unrelated": int(ov.sum()), "candidates": int(len(w)),
                                       "classes_of_overlap_candidates": dict(collections.Counter(cc[ov]))}
    w = hi[(hi.mass_idea_delphes > 4.9) & (hi.mass_idea_delphes < 5.7)]
    org = {"not_a_photon_pdg": collections.Counter(), "direct_parent": collections.Counter(),
           "pi0_eta_grandparent": collections.Counter(), "photon_parent": collections.Counter()}
    for k in (1, 2):
        nl, par = w[f"p{k}_nlink"], w[f"p{k}_parent"]
        org["photon_parent"].update(name(p) for p in par[nl > 0])
        org["not_a_photon_pdg"].update(f"{name(p)} (from {name(q)})" for p, q in zip(w[f"p{k}_nonph_pdg"][nl == 0], w[f"p{k}_nonph_parent"][nl == 0]))
        dm = (nl > 0) & ~par.isin((111, 221))
        org["direct_parent"].update(name(p) for p in par[dm])
        org["pi0_eta_grandparent"].update(f"{name(p)} <- {name(g)}" for p, g in zip(par[par.isin((111, 221))], w[f"p{k}_gparent"][par.isin((111, 221))]))
    res["origin"] = {k: dict(v.most_common(15)) for k, v in org.items()}
    res["origin"]["design"] = "idea_delphes"
    res["notes"] = ("Truth read back after selection via entry_map (fixes the rdfentry_ mismatch that invalidated "
                    "gg_design_breakdown_cut0p4_20261206.json). Score from Delphes IDEA photons; only the mass is per design. "
                    "'resolved' = partner reconstructed above the veto threshold: upper bound on a pi0/eta veto. "
                    "Slice events: test split only.")
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: res[k] for k in ("inputs", "nominal_2gev", "unrelated_overlap", "origin")}, indent=1)[:6000])
    for d in DESIGNS:
        print(d, "threshold scan resolved:", {t: v["resolved"] for t, v in res["threshold_scan"][d].items()})
        print(d, "bdt scan:", {c: (v["candidates"], v["classes"]["resolved"], v["classes"]["merged"], v["classes"]["lost"]) for c, v in res["bdt_cut_scan"][d].items()})
    if a.fig:
        plot(res, a.fig)


def plot(res, fig_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = {"resolved": "#257de0", "merged": "#f47230", "lost": "#00b894", "partner not reconstructed": "#f2a600",
            "other (Dalitz, direct, not a photon)": "#ee7fac"}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    # left: threshold scan, idea_delphes and best
    for d, ls in (("idea_delphes", "-"), ("idea_crystal", "--"), ("cld", ":")):
        sc = res["threshold_scan"][d]
        ts = [float(t) for t in sc]
        n = [sum(v.values()) for v in sc.values()]
        for c in ("resolved", "lost"):
            axs[0].plot(ts, [100 * v[c] / max(1, m) for v, m in zip(sc.values(), n)], ls, color=cols[c], lw=2, marker="o", ms=5,
                        label=f"{c}, {d}")
    axs[0].set_xscale("log"); axs[0].set_xlabel("veto-partner threshold t [GeV]"); axs[0].set_ylabel("candidates [%]")
    axs[0].set_title("BDT > 0.4: π0/η partner resolved vs lost", fontsize=11)
    axs[0].legend(fontsize=7, frameon=False); axs[0].grid(alpha=0.25)
    # right: classes vs BDT cut (idea_delphes), stacked fractions
    sc = res["bdt_cut_scan"]["idea_delphes"]
    labels = ["none" if float(c) < 0 else f"> {c}" for c in sc]
    bottom = np.zeros(len(sc))
    for c, col in cols.items():
        keys = [c] if c in CLASSES else ["Dalitz", "direct", "not a photon"]
        v = np.array([100 * sum(x["classes"][k] for k in keys) / max(1, x["candidates"]) for x in sc.values()])
        axs[1].bar(labels, v, bottom=bottom, color=col, edgecolor="white", linewidth=2, width=0.6, label=c)
        bottom += v
    for i, x in enumerate(sc.values()):
        axs[1].text(i, 101, f"n={x['candidates']}", ha="center", fontsize=8, color="#444")
    axs[1].set_ylim(0, 108); axs[1].set_xlabel("γγ BDT score cut"); axs[1].set_ylabel("candidates [%]")
    axs[1].set_title("idea_delphes, t = 2 GeV, 20 slice files (test split)", fontsize=11)
    axs[1].legend(fontsize=7, frameon=False, loc="lower left")
    for ax in axs:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(fig_path, dpi=130)
    print("wrote", fig_path)


if __name__ == "__main__":
    main()
