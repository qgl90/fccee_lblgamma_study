#!/usr/bin/env python3
"""sigma(alpha_gamma) against the Lambda_b mass resolution, from the Fisher information of the toy-fit model (no toys).

Same model, yields and floated parameters as the toys: DSCB x (1 - alphaG alphaL x) acceptance, exponential x polynomial
background, optional Lambda eta with free fraction. Only the mass shapes change: the signal core width, and the Lambda eta
mass shape, interpolated between the fitted shapes of the 2026-12-05 per-design inputs. Yields, selection, acceptance and
background stay those of the reference detector. Checked against the toys at both f(Lambda_b).

  myenv/bin/python rootfit_mh/studies/fccee_v5_shapes/alpha_vs_mass_resolution.py --out OUT.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REF = HERE / "out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow"
OLD = HERE / "out_designs_20261205"
ALPHA_LAMBDA = 0.754
M = np.linspace(4700, 6500, 1801); M = (M[1:] + M[:-1]) / 2
X = np.linspace(-1, 1, 101); X = (X[1:] + X[:-1]) / 2
TOYS_OLD = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/toys/lb_designs_alpha0p82_20261205")


def norm(y):
    return y / y.sum()


def dscb(mean, sigma, al, nl, ar, nr):
    t, out = (M - mean) / sigma, np.empty(len(M))
    mid, lo, hi = (t >= -al) & (t <= ar), t < -al, t > ar
    out[mid] = np.exp(-t[mid]**2 / 2)
    for s, a, n, sign in ((lo, al, nl, -1), (hi, ar, nr, 1)):
        out[s] = np.exp(-a * a / 2) * (1 + a / n * (sign * t[s] - a)) ** (-n)
    return norm(out)


def poly(c):
    return norm(1 + sum(v * X**(i + 1) for i, v in enumerate(c)))


def acceptance(l):
    n = 1 - 0.5 * l[1] + 3 / 8 * l[3]
    c = (l[0], l[1] * 1.5 - l[3] * 30 / 8, l[2] * 2.5, l[3] * 35 / 8)
    return 1 + sum(v / n * X**(i + 1) for i, v in enumerate(c))


def first(d, *names):
    return [d[n][0] for n in names]


def eta_mass(path):
    p = json.loads((path / "feeddown/feeddown_lambda_eta.json").read_text())["parametric"]["mass"]
    f = p["fFlatE"][0]
    return (1 - f) * dscb(*first(p, "massE", "sigmaE", "alphaLE", "nLE", "alphaRE", "nRE")) + f / len(M)


ROWS = {json.loads((OLD / d / "fit_inputs.json").read_text())["signal_mass"]["sigmaCB"][0]: eta_mass(OLD / d)
        for d in ("best", "allegro", "nominal", "cld")}


def eta_shape(sigma):
    s = sorted(ROWS)
    sigma = float(np.clip(sigma, s[0], s[-1]))
    j = min(int(np.searchsorted(s, sigma, side="right")), len(s) - 1)
    w = (s[j] - sigma) / (s[j] - s[j - 1])
    return w * ROWS[s[j - 1]] + (1 - w) * ROWS[s[j]]


def sigma_alpha(fit, feed, scale=1., sigma=None, eta=False, signal=None):
    sm = fit["signal_mass"]
    pars = first(signal or sm, "massBCB", "sigmaCB", "alphaLCB", "nL", "alphaRCB", "nR")
    if sigma is not None:
        pars[1] = sigma
    ms, acc, a = dscb(*pars), acceptance(first(fit["acceptance"], "c1P", "c2P", "c3P", "c4P")), fit["alpha_gen_for_toys"]
    ang = lambda v: norm(acc * (1 - v * ALPHA_LAMBDA * X))  # noqa: E731
    bs, y = fit["background_shape"], fit["yields_fit_range"]
    k = bs["CombSlopenCombBkg_per_MeV"][0]
    mb, xb = norm(np.exp(k * (M - 5600))), poly(first(bs, "aP1", "aP2", "aP3", "aP4"))
    S, B, E = y["signal"] * scale, y["background_total_conservative"], feed["expected_yield"] * scale if eta else 0.
    n = S + B + E
    sig, bkg = np.outer(ms, ang(a)), np.outer(mb, xb)
    p = S * sig + B * bkg
    grads = [S * np.outer(ms, (ang(a + 1e-3) - ang(a - 1e-3)) / 2e-3), n * (sig - bkg), B * np.outer(mb * (M - (mb * M).sum()), xb) * 1e-3]
    if eta:
        e = np.outer(eta_shape(pars[1]), poly(first(feed["parametric"]["ctp"], "eP1", "eP2", "eP3", "eP4")))
        p = p + E * e; grads.append(n * (e - bkg))
    g = np.array([q.ravel() for q in grads])
    return float(np.sqrt(np.linalg.inv((g / p.ravel()) @ g.T)[0, 0]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    fit, feed = json.loads((REF / "fit_inputs.json").read_text()), json.loads((REF / "feeddown/feeddown_lambda_eta.json").read_text())
    toys = json.loads((REPO / "docs/data/lb_alpha_gamma_toys_flb0084_20261223.json").read_text())["results"]
    out = {"checks": {}, "designs": {}, "scan": []}
    for f, s in (("flb0100", 1.), ("flb0084", 0.84)):
        for cfg, eta in (("ref", False), ("eta_free", True)):
            out["checks"][f"{f} {cfg}"] = {"fisher": sigma_alpha(fit, feed, s, eta=eta), "toys": toys[f][cfg]["alphaG"]["mean_error"]}
    for d in ("nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"):  # v1 shapes, 0.10
        di = json.loads((OLD / d / "fit_inputs.json").read_text())
        out["checks"][f"5 December, v1 {d}"] = {"fisher": sigma_alpha(fit, feed, signal=di["signal_mass"]),
                                                "toys": json.loads((TOYS_OLD / d / "toy_summary.json").read_text())["alphaG"]["mean_error"]}
    for k, v in out["checks"].items():
        print(f"{k:32s} fisher {v['fisher']:.5f} toys {v['toys']:.5f}")
    # v4 widths: Lambda gamma signal of the whole-event engine, 1,000 events, relative to Delphes; core width scaled alike.
    lb = json.loads((REPO / "docs/data/whole_event_chains_20261223.json").read_text())["cases"]["lb_signal"]
    base, core = lb["delphes"]["half68_mev"], fit["signal_mass"]["sigmaCB"][0]
    for d in ("delphes", "idea_delphes", "cld", "allegro", "grainita", "idea_crystal", "best"):
        w = (lb[d] if d == "delphes" else lb[d]["v4"])["half68_mev"]
        s = core * w / base
        out["designs"][d] = {"half68_mev": w, "core_mev": s, "no_eta": sigma_alpha(fit, feed, 0.84, s), "eta_free": sigma_alpha(fit, feed, 0.84, s, True)}
        print(d, {k: round(v, 5) for k, v in out["designs"][d].items()})
    for s in (10, 15, 20, 30, 40, 50, 60, 80, 100, 120):
        out["scan"].append({"core_mev": s, "no_eta": sigma_alpha(fit, feed, 0.84, s)})
    clean = json.loads(json.dumps(fit)); clean["yields_fit_range"]["background_total_conservative"] = 1.
    out["no_background"] = sigma_alpha(clean, feed, 0.84)
    print("scan", [(r["core_mev"], round(r["no_eta"], 5)) for r in out["scan"]], "no background", round(out["no_background"], 5))
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
