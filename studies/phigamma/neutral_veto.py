#!/usr/bin/env python3
"""Bs -> phi eta and phi pi0 under the phi gamma peak: how many survive the frozen BDT, the mass window and a pi0/eta veto.

Input: Stage 1 of config/studies/bs2phigamma_neutral_veto_20261225.yaml, which stores every photon above 0.2 GeV.
Veto: the candidate photon makes a pi0 or eta mass with any other photon of the event above a minimum energy. The best
of a grid of vetoes is chosen per design: smallest sigma_stat(S) (+) fake S, with the fake S at the top of the theory range.

  python studies/phigamma/neutral_veto.py --stage1 STUDY_OUTPUT/stage1 --out docs/data/bs2phigamma_neutral_veto.json

Denominator of every efficiency: forced decays generated. Truth is read only after the selection: phi gamma = matched
candidate; phi eta and phi pi0 = both tracks from one phi, whatever the photon (a merged pi0 has no unique truth link).
"""
import argparse
import itertools
import json
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/phigamma"))
from apply_phigamma_bdt import MODELS, models, one  # noqa: E402

M_BS, M_PI0, M_ETA = 5.36693, 0.1349768, 0.547862
R_ECAL, Z_ECAL = 2250., 2500.                      # mm, as config/calo_designs_v4.json
CUT_KEY, CUT_EFF = "noDLshape", "0.9"
SIGNAL = "bs2phigamma"
B_SIGNAL = 3.4e-5
# B(gamma gamma), then (B, S) at the central value and at the top of the range: QCD factorisation, arXiv:0910.5237
MODES = {"bs2phieta": (0.3936, (1.0e-6, 0.21), (4.2e-6, 0.83)), "bs2phipi0": (0.988, (0.12e-6, 0.40), (0.17e-6, 0.72))}
# sigma_stat(S) at 6e12 Z with background, before any veto (docs/BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md)
SIGMA_S = {"idea_crystal": 0.0027, "idea_delphes": 0.0035, "cld": 0.0043}
E_MIN = (0.2, 0.5, 1.0, 2.0)                       # GeV, second photon
W_PI0, W_ETA = (0., .010, .020, .035, .060, .090), (0., .015, .030, .050, .080, .120, .160)  # GeV, half-widths; 0 = no veto


def pairs(path):
    """Per candidate, in the order of apply_phigamma_bdt.one: the other photons (energy, m(gamma gamma), distance at the
    ECAL in mm) and the mass of the B candidate with that photon added."""
    with uproot.open(path) as r:
        a = r["events"].arrays(["bp_photon_index", "bp_energy", "bp_px", "bp_py", "bp_pz", "calo_photon_index",
                                "calo_photon_energy", "calo_photon_theta", "calo_photon_phi"])
    th, ph, e = (ak.values_astype(a["calo_photon_" + k], np.float64) for k in ("theta", "phi", "energy"))
    u = {"x": np.sin(th) * np.cos(ph), "y": np.sin(th) * np.sin(ph), "z": np.cos(th)}
    path_length = 1 / np.maximum(np.sin(th) / R_ECAL, abs(u["z"]) / Z_ECAL)
    photon = ak.zip({"i": a["calo_photon_index"], "e": e, "l": path_length, **u})
    cand = ak.zip({"i": a["bp_photon_index"], "e": ak.values_astype(a["bp_energy"], np.float64),
                   **{k: ak.values_astype(a["bp_p" + k], np.float64) for k in "xyz"}})
    c, g = ak.unzip(ak.cartesian([cand, photon], nested=True))
    own = g.i == c.i
    if not ak.all(ak.sum(own, axis=2) == 1):
        raise ValueError(f"{path}: candidate photon missing from calo_photon_*")
    g0 = ak.firsts(g[own], axis=2)
    c, g = c[~own], g[~own]
    cos = g0.x * g.x + g0.y * g.y + g0.z * g.z
    m2 = (c.e + g.e) ** 2 - sum((c[k] + g.e * g[k]) ** 2 for k in "xyz")
    out = {"e": g.e, "mgg": np.sqrt(np.maximum(2 * g0.e * g.e * (1 - cos), 0)),
           "distance": np.sqrt(sum((g0.l * g0[k] - g.l * g[k]) ** 2 for k in "xyz")), "mass": np.sqrt(np.maximum(m2, 0))}
    return ak.flatten(ak.zip(out), axis=1)


def load(folder, model_dir):
    files = sorted(Path(folder).glob("chunk_*.root"))
    if not files:
        raise SystemExit(f"no Stage 1 files in {folder}")
    scored = [one((str(f), model_dir, 0)) for f in files]
    x = {k: np.concatenate([s[0][k] for s in scored]) for k in scored[0][0]}
    p = ak.concatenate([pairs(str(f)) for f in files])
    if len(p) != len(x["event"]):
        raise ValueError(f"{folder}: scores and photon pairs are not aligned")
    x["passed"] = x["score_" + CUT_KEY] > np.take(models(model_dir)[CUT_KEY][1][CUT_EFF], x["fold"])
    return x, p, sum(s[1] for s in scored)


def vetoed(p, e_min, w_pi0, w_eta):
    near = (abs(p.mgg - M_PI0) < w_pi0) | (abs(p.mgg - M_ETA) < w_eta)
    return ak.to_numpy(ak.any(near & (p.e > e_min), axis=1))


def fake_s(eff, scenario):
    """Fake S per mode: rate relative to phi gamma times the S of the mode."""
    return {m: v[scenario][0] * v[0] * eff[m] / (B_SIGNAL * eff[SIGNAL]) * v[scenario][1] for m, v in MODES.items()}


def sigma_after(sigma, b_over_s, kept):
    """Statistical error when the veto keeps this fraction of the signal and, conservatively, all of the background."""
    return sigma * np.sqrt((1 + b_over_s / kept) / (1 + b_over_s) / kept)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage1", type=Path, required=True, help="folder with <sample>__<design>/chunk_*.root")
    ap.add_argument("--designs", nargs="+", default=list(SIGMA_S), choices=list(SIGMA_S))
    ap.add_argument("--models", default=MODELS)
    ap.add_argument("--background", type=Path, default=REPO / "docs/data/bs2phigamma_design_background_20261225.json")
    ap.add_argument("--merge-mm", type=float, default=25., help="also merge photon pairs closer than this (distance designs)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    background = json.loads(a.background.read_text())["designs"]
    result = {}
    for d in a.designs:
        half = background[d]["half_window_mev"] / 1e3
        est, kept_full = background[d]["estimate"]["BDT only"], background[d]["noDLshape @ 0.9"]["signal_kept"]
        b_over_s = est["error_growth"] ** 2 * kept_full - 1
        window = lambda m: abs(m - M_BS) < half  # noqa: E731
        S = {}
        for s in (SIGNAL, *MODES):
            x, p, n = load(a.stage1 / f"{s}__{d}", a.models)
            q, k = x["leg_parent_pdg"], x["leg_parent_index"]
            true = x["truth_matched"] == 1 if s == SIGNAL else (q[:, 0] == 333) & (q[:, 1] == 333) & (k[:, 0] == k[:, 1])
            S[s] = {"x": x, "p": p, "n": n, "true": true}

        def count(s, mask):
            return len(np.unique(S[s]["x"]["event"][mask & S[s]["true"]]))

        r = {"half_window_mev": 1e3 * half, "background_over_signal": b_over_s, "steps": {}}
        for s, v in S.items():
            peak = window(v["x"]["mass"])
            v["selected"] = peak & v["x"]["passed"]
            n = {"generated": v["n"], "reconstructed in the window": count(s, peak), "and BDT": count(s, v["selected"])}
            r["steps"][s] = {**n, "bdt_efficiency": n["and BDT"] / max(n["reconstructed in the window"], 1)}
        eff = lambda veto: {s: count(s, v["selected"] & ~vetoed(v["p"], *veto)) / v["n"] for s, v in S.items()}  # noqa: E731
        grid = []
        for veto in [(0., 0., 0.)] + [v for v in itertools.product(E_MIN, W_PI0, W_ETA) if v[1] or v[2]]:
            e = eff(veto)
            if not e[SIGNAL]:
                continue
            e0 = grid[0]["efficiency"] if grid else e
            f = [fake_s(e, i) for i in (1, 2)]
            stat = float(sigma_after(SIGMA_S[d], b_over_s, e[SIGNAL] / e0[SIGNAL]))
            grid.append({"e_min_gev": veto[0], "half_width_pi0_mev": 1e3 * veto[1], "half_width_eta_mev": 1e3 * veto[2], "efficiency": e,
                         "efficiency_error": {s: max(e[s] * S[s]["n"], 1) ** .5 / S[s]["n"] for s in e},
                         "kept_by_veto": {s: e[s] / e0[s] if e0[s] else None for s in e}, "sigma_stat": stat,
                         "fake_s_central": f[0], "fake_s_upper": f[1], "total_upper": float(np.hypot(stat, sum(f[1].values())))})
        if not grid:
            raise SystemExit(f"{d}: no phi gamma signal selected")
        r["no_veto"], r["best_veto"] = grid[0], min(grid, key=lambda g: g["total_upper"])
        r["grid"] = grid
        # Coarser merging: photon pairs closer than merge_mm seen as one cluster, which no veto can remove. The BDT was not run
        # on such a cluster: the efficiency of the phi gamma signal is used.
        if d != "idea_delphes":
            bdt = r["steps"][SIGNAL]["bdt_efficiency"]
            r["merged"] = {"merge_mm": a.merge_mm, "efficiency": {
                s: count(s, ak.to_numpy(ak.any((S[s]["p"].distance < a.merge_mm) & window(S[s]["p"].mass), axis=1))) / S[s]["n"] * bdt for s in MODES}}
            signal = r["no_veto"]["efficiency"][SIGNAL]
            r["merged"]["fake_s_upper"] = fake_s({**r["merged"]["efficiency"], SIGNAL: signal}, 2)
        result[d] = r
        print(f"\n{d}: window +-{1e3 * half:.0f} MeV")
        for s, v in r["steps"].items():
            print(f"  {s:12s} generated {v['generated']:6d}  in window {v['reconstructed in the window']:5d}  BDT {v['and BDT']:5d}"
                  f"  (BDT efficiency {v['bdt_efficiency']:.2f})")
        for lab in ("no_veto", "best_veto"):
            g = r[lab]
            print(f"  {lab}: E > {g['e_min_gev']} GeV, pi0 +-{g['half_width_pi0_mev']:.0f}, eta +-{g['half_width_eta_mev']:.0f} MeV | kept",
                  {s: None if v is None else round(v, 2) for s, v in g["kept_by_veto"].items()},
                  f"| sigma_stat {g['sigma_stat']:.4f} fake S {sum(g['fake_s_central'].values()):.4f} (up to {sum(g['fake_s_upper'].values()):.4f})")
        if "merged" in r:
            print(f"  pairs within {a.merge_mm:.0f} mm merged: extra fake S up to {sum(r['merged']['fake_s_upper'].values()):.4f}, not removable by the veto")
    a.out.write_text(json.dumps({"inputs": {"B_signal": B_SIGNAL, "modes": MODES, "sigma_s": SIGMA_S, "stage1": str(a.stage1)}, "designs": result}, indent=1) + "\n")


if __name__ == "__main__":
    main()
