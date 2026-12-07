#!/usr/bin/env python3
"""ROUGH CP sensitivity for B -> pi l l at Tera-Z from the reconstructable yields (truth_acceptance.py output).

B0 -> pi0 l l: the final state is self-conjugate, so the production flavour must be tagged
(eps_eff = eps_tag (1 - 2 w)^2, config/radiative_bf_reference.json flavour_tagging) and B0 mixing makes
the asymmetry time-dependent: A(t) = S sin(dm t) - C cos(dm t). The decay time comes from the dilepton
vertex and the B momentum. Fisher information per tagged event (perfect time resolution, no background,
small asymmetries), with x = x_d and the exponential decay-time distribution:
  <sin^2> = 2x^2/(1+4x^2), <cos^2> = 1 - <sin^2>, <sin cos> = x/(1+4x^2)
  -> sigma(S) = sqrt(<cos^2>/det) / sqrt(N eps_eff), sigma(C) = sqrt(<sin^2>/det) / sqrt(N eps_eff).
B+ -> pi+ l l: self-tagged by the pion charge; direct A_CP with sigma = sqrt((1 - A^2)/N).
Yields: muon + electron reconstructable decays (cutoff 0.2 GeV, BTOSLLBALL q^2 shape); these are upper
bounds (no selection, no backgrounds, Delphes electrons without bremsstrahlung).
SM inputs: Hambrock, Khodjamirian, Rusov, PRD 92, 074020 (2015), arXiv:1506.07760, Table 4 (bins [0.05,2],
[2,4], [4,6], [6,8], [1,6] GeV^2; compared here with the nearest of our bins, approximate).

Usage: myenv/run python studies/b2pill/cp_sensitivity.py --acceptance docs/data/b2pill_truth_acceptance_20261207.json \
          --out docs/data/b2pill_cp_sensitivity_20261207.json
"""
import argparse
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--acceptance", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    acc = json.loads(Path(a.acceptance).read_text())
    rr = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    ref = json.loads((REPO / "config/b2pill_reference.json").read_text())
    x = rr["mixing"]["x_d"]["value"]
    s2 = 2 * x * x / (1 + 4 * x * x); c2 = 1 - s2; sc = x / (1 + 4 * x * x); det = s2 * c2 - sc * sc
    kS, kC = math.sqrt(c2 / det), math.sqrt(s2 / det)
    eps = {"baseline": rr["flavour_tagging"]["baseline_eps_eff"], "optimistic": rr["flavour_tagging"]["optimistic_eps_eff"],
           "upper": rr["flavour_tagging"]["upper_eps_eff"]}
    sm = ref["theory"].get("ACP_HKR2015")
    res = {"x_d": x, "fisher": {"sin2": s2, "cos2": c2, "sincos": sc, "kS": kS, "kC": kC}, "eps_eff": eps, "bins": {},
           "sm": sm, "notes": __doc__.split("Usage")[0]}
    b0m, b0e = acc["samples"]["bd2pi0mumu_ball"]["bins"], acc["samples"]["bd2pi0ee_ball"]["bins"]
    bum, bue = acc["samples"]["bu2pimumu_ball"]["bins"], acc["samples"]["bu2piee_ball"]["bins"]
    for (k, m0), e0, mu, eu in zip(b0m.items(), b0e.values(), bum.values(), bue.values()):
        n0 = m0["expected_teraz_t0p2"] + e0["expected_teraz_t0p2"]
        nu = mu["expected_teraz_t0p2"] + eu["expected_teraz_t0p2"]
        r = {"N_B0_pi0ll": n0, "N_Bu_pill": nu, "Bu_ACP_sigma": 1 / math.sqrt(max(nu, 1e-9)),
             "B0": {lab: {"sigma_S": kS / math.sqrt(max(n0 * e, 1e-9)), "sigma_C": kC / math.sqrt(max(n0 * e, 1e-9))}
                    for lab, e in eps.items()}}
        res["bins"][k] = r
        print(f"q2 {k:13s} N(B0) {n0:6.0f}  sigma S/C (eps 0.236) {r['B0']['baseline']['sigma_S']:.3f}/{r['B0']['baseline']['sigma_C']:.3f}"
              f"  (eps 0.5) {r['B0']['upper']['sigma_S']:.3f}/{r['B0']['upper']['sigma_C']:.3f}   N(B+) {nu:6.0f} sigma A_CP {r['Bu_ACP_sigma']:.4f}")
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
