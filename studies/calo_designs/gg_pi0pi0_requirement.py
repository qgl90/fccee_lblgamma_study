#!/usr/bin/env python3
"""How much B0 -> pi0 pi0 rejection does B0 -> gamma gamma need, for a given branching fraction?

Same frozen candidates, cuts, veto factors and templates as gg_pi0pi0_rejection.py. New: the pi0pi0 yield is not
perfectly known. It enters the Asimov Fisher matrix with a Gaussian constraint of relative width `delta`
(0 = the frozen assumption; 0.13 = PDG 2026 branching fraction, 1.46 +- 0.19 e-6; smaller = measured in situ with
resolved pi0 pi0). Shapes are fixed, so differences between the pi0pi0 and gamma gamma mass shapes are used by the fit.

kappa = eff(pi0pi0) / eff(gamma gamma) in the fit window, after cut and veto: the relative efficiency a detector and
selection must reach. For each design, delta and target branching fraction the script gives the largest kappa with
BF / sigma(BF) >= 5 (observation); values at the scan edge (1e4 x today's kappa) are only lower bounds. It also gives
the smallest branching fraction with BF / sigma(BF) >= 5 when the pi0pi0 yield is divided by 1, 3, 10 or removed.

Limitations: Gaussian (Fisher) significance; Z -> qq background as in the frozen study (nominal mass shape, yield about
8-10% high); no uncertainty on the Z -> qq shape; pi0pi0 not reduced by the veto, as in the frozen study.

  env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/calo_designs/gg_pi0pi0_requirement.py --out OUT.json
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import limit_reach  # noqa: E402
import gg_sm_reach as gsr  # noqa: E402
import gg_pi0pi0_rejection as rej  # noqa: E402

gsr.limit_reach = limit_reach  # gg_pi0pi0_rejection expects it as an attribute
SM = gsr.BF["bd2gammagamma"]
DELTAS = [0., 0.01, 0.02, 0.05, 0.13]
REJECTIONS = [1., 3., 10., float("inf")]  # extra pi0pi0 rejection on top of today's selection
TARGETS = [0.25 * SM, 0.5 * SM, SM, 2 * SM, 5 * SM]


def significance(comps, yields, delta):
    """N(B0) / sigma(N(B0)) with free B0, Bs, Z->qq and a pi0pi0 yield constrained to `delta`."""
    n = np.maximum(sum(y * c for y, c in zip(yields, comps)), 1e-12)
    use = 4 if delta > 0 and yields[3] > 0 else 3
    j = np.vstack(comps[:use])
    info = (j / n) @ j.T
    if use == 4:
        info[3, 3] += 1. / (delta * yields[3]) ** 2
    return yields[0] / np.sqrt(np.linalg.inv(info)[0, 0])


def largest_scale(comps, yields, delta, z=5.):
    """Largest factor on the pi0pi0 yield that keeps the significance at z; 0 if impossible even without it."""
    f = lambda s: significance(comps, [*yields[:3], s * yields[3]], delta)  # noqa: E731
    if f(0.) < z:
        return 0.
    lo, hi = 1e-4, 1e4
    if f(hi) >= z:
        return hi
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if f(mid) >= z else (lo, mid)
    return lo


def smallest_bf(comps, yields, delta, rejection, z=5.):
    """Smallest B0 -> gamma gamma branching fraction with significance z, for a pi0pi0 yield divided by `rejection`."""
    peak = 0. if np.isinf(rejection) else yields[3] / rejection
    lo, hi = 1e-3, 1e3  # in units of the SM value
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        lo, hi = (lo, mid) if significance(comps, [mid * yields[0], yields[1], yields[2], peak], delta) >= z else (mid, hi)
    return hi * SM


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cands", default=rej.DEFAULT_CANDS)
    ap.add_argument("--reach", default=str(rej.DEFAULT_REACH), help="reach JSON the cuts and weights come from")
    ap.add_argument("--rejection", default=str(rej.DEFAULT_OUT), help="gg_pi0pi0_rejection.py output for that reach")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    df = pd.read_parquet(a.cands)
    meta = json.loads(Path(a.cands + ".meta.json").read_text())
    frozen = json.loads(Path(a.rejection).read_text())["designs"]
    z, _, ref = rej._weighted_background(df, a, meta)
    bf_pipi = ref["modes"]["B0_pi0pi0"]["value"] * ref["B_pi0_gg"]["value"] ** 2
    out = {"inputs": {"cands": a.cands, "reach": a.reach, "rejection": a.rejection, "SM_BF": SM, "BF_pi0pi0_x_Bgg2": bf_pipi, "deltas": DELTAS}, "designs": {}}
    for d in rej.DESIGN_ORDER:
        cut, y = frozen[d]["reference_cut"], frozen[d]["baseline"]["yields"]
        comps = rej._components(df, z, None, d, cut, ref, meta)[0]
        yields = [y["B0"], y["Bs"], y["zbb"], y["pi0pi0"]]
        kappa = yields[3] / yields[0] * SM / bf_pipi
        rec = {"cut": cut, "kappa": kappa, "pi0pi0_per_signal": yields[3] / yields[0], "Z_frozen": frozen[d]["baseline"]["Z_B0"],
               "Z_SM": {str(x): significance(comps, yields, x) for x in DELTAS}, "kappa_max_5sigma": {}}
        for t in TARGETS:
            scaled = [yields[0] * t / SM, *yields[1:]]
            rec["kappa_max_5sigma"][f"{t:.3g}"] = {str(x): kappa * largest_scale(comps, scaled, x) for x in DELTAS}
        rec["bf_5sigma"] = {str(x): {str(r): smallest_bf(comps, yields, x, r) for r in REJECTIONS} for x in (0., 0.13)}
        out["designs"][d] = rec
        print(f"{d:13s} kappa={kappa:.3f} pipi/sig={rec['pi0pi0_per_signal']:5.1f} frozen Z={rec['Z_frozen']:5.1f} Z(delta)="
              + " ".join(f"{x:.0%}:{v:.1f}" for x, v in zip(DELTAS, rec["Z_SM"].values())), flush=True)
        for x, r in rec["bf_5sigma"].items():
            print(f"     smallest BF at 5 sigma, delta={float(x):.0%}: " + " ".join(f"/{k}:{v:.2e}" for k, v in r.items()))
        for t, r in rec["kappa_max_5sigma"].items():
            print(f"     BF={t}: " + " ".join(f"{float(x):.0%}:{v:.3g}" for x, v in r.items()))
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
