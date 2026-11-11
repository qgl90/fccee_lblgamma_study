#!/usr/bin/env python3
"""Lambda eta feed-down figures: fitted lineshapes and the expected fit-model composition.

feeddown_lambda_eta_shapes.png  selected Lambda eta MC in m and cos theta_p (projections stored
                                by derive_feeddown_template.py) with the fitted DSCB + flat and
                                RooPolynomial_4 shapes used by toys_with_feeddown.py
feeddown_model_components.png   the toy model for the baseline selection at N_Z = 6e12:
                                signal, Lambda eta and combinatorial components (expected yields)
PDFs are evaluated in numpy with the RooFit definitions and normalised numerically.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import talk_style as ts
import matplotlib.pyplot as plt

INPUTS = ts.REPO / "rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow"
SEL = r"BDT $>0.99684$, $|\Delta m(p\pi)|\leq 3$ MeV, narrow Arm. veto"


def dscb(x, m0, s, al, nl, ar, nr):
    t = (x - m0) / s
    out = np.exp(-0.5 * t * t)
    lo, hi = t < -al, t > ar
    out[lo] = (nl / al) ** nl * np.exp(-0.5 * al * al) * (nl / al - al - t[lo]) ** (-nl)
    out[hi] = (nr / ar) ** nr * np.exp(-0.5 * ar * ar) * (nr / ar - ar + t[hi]) ** (-nr)
    return out


def norm(x, y):
    return y / np.trapezoid(y, x)


def eta_mass(x, p):
    v = lambda k: p[k][0]  # noqa: E731
    cb = norm(x, dscb(x, v("massE"), v("sigmaE"), v("alphaLE"), v("nLE"), v("alphaRE"), v("nRE")))
    return v("fFlatE") / (x[-1] - x[0]) + (1 - v("fFlatE")) * cb


def poly(x, coefs):
    return norm(x, 1 + sum(c * x ** (i + 1) for i, c in enumerate(coefs)))


def sig_angle(x, alpha, l):
    nl = 1 - 0.5 * l[1] + 3 / 8 * l[3]
    c = [1, l[0] / nl, (1.5 * l[1] - 30 / 8 * l[3]) / nl, 2.5 * l[2] / nl, 35 / 8 * l[3] / nl]
    return norm(x, (1 - alpha * 0.754 * x) * sum(ci * x ** i for i, ci in enumerate(c)))


def shapes(fd, out):
    pr, par = fd["projections"], fd["parametric"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=ts.WIDE)
    for ax, key, xl, f, tag in ((a1, "mass", r"$m(p\pi\gamma)$ [MeV]", lambda x: eta_mass(x, par["mass"]), "mass"),
                                (a2, "ctp", r"$\cos\theta_p$", lambda x: poly(x, [par["ctp"][f"eP{i}"][0] for i in range(1, 5)]), "ctp")):
        e = np.array(pr[f"{key}_edges"]); h = np.array(pr[key], float)
        w = np.diff(e); n = h.sum()
        ts.points(ax, e, h, label=r"$\Lambda_b\to\Lambda\eta(\gamma\gamma)$ MC, selected")
        x = np.linspace(e[0], e[-1], 1500)
        ax.plot(x, f(x) * n * w[0], color=ts.COLORS["lambda_eta"], lw=2.2,
                label=("DSCB + flat fit" if key == "mass" else r"4th-order polynomial fit")
                + rf"  ($\chi^2/{{\rm ndf}}={par[tag]['chi2_ndf']:.2f}$)")
        hs = np.array(pr[f"{key}_soft"], float)
        ax.stairs(hs * n / hs.sum(), e, color=ts.COLORS["aux"], ls=":", lw=1.6, label="BDT $>0.9$ (shape check, normalised)")
        ax.set(xlabel=xl, ylabel=f"candidates / {w[0]:.0f} MeV" if key == "mass" else f"candidates / {w[0]:.2f}")
        ax.set_ylim(0, None); ts.headroom(ax, 1.8 if key == "mass" else 1.55)
        ax.legend(loc="upper left", bbox_to_anchor=(0, 0.84), fontsize=10)
        ts.label(ax, sub=SEL if key == "mass" else rf"{fd['raw_candidates']:,} MC candidates; corr$(m,\cos\theta_p)={fd['corr_m_ctp']:+.4f}$".replace(",", r"$\,$", 1))
    ts.save(fig, "feeddown_lambda_eta_shapes.png", out)


def components(fi, fd, out):
    y = fi["yields_fit_range"]; S, B, E = y["signal"], y["background_total_conservative"], fd["expected_yield"]
    sm, bs, acc = fi["signal_mass"], fi["background_shape"], fi["acceptance"]
    xm = np.linspace(4700, 6500, 1801); xc = np.linspace(-1, 1, 801)
    m_sig = norm(xm, dscb(xm, *(sm[k][0] for k in ("massBCB", "sigmaCB", "alphaLCB", "nL", "alphaRCB", "nR"))))
    m_cmb = norm(xm, np.exp(bs["CombSlopenCombBkg_per_MeV"][0] * xm))
    m_eta = eta_mass(xm, fd["parametric"]["mass"])
    c_sig = sig_angle(xc, fi["alpha_gen_for_toys"], [acc[f"c{i}P"][0] for i in range(1, 5)])
    c_cmb = poly(xc, [bs[f"aP{i}"][0] for i in range(1, 5)])
    c_eta = poly(xc, [fd["parametric"]["ctp"][f"eP{i}"][0] for i in range(1, 5)])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=ts.WIDE)
    for ax, x, comps, bw, xl, unit in ((a1, xm, (m_sig, m_eta, m_cmb), 30., r"$m(p\pi\gamma)$ [MeV]", "30 MeV"),
                                       (a2, xc, (c_sig, c_eta, c_cmb), 0.05, r"$\cos\theta_p$", "0.05")):
        ys = [S * comps[0] * bw, E * comps[1] * bw, B * comps[2] * bw]
        ax.stackplot(x, ys[2], ys[1], colors=[ts.COLORS["comb"], ts.COLORS["lambda_eta"]], alpha=0.55,
                     labels=[rf"combinatorial $Z\to q\bar q$ ({B / 1e3:.0f}k)", rf"$\Lambda_b\to\Lambda\eta$ feed-down ({E / 1e3:.0f}k)"])
        ax.plot(x, ys[0] + ys[1] + ys[2], color="black", lw=2, label="total model")
        ax.plot(x, ys[0], color=ts.COLORS["signal"], lw=2.2, ls="--", label=rf"$\Lambda_b\to\Lambda\gamma$ signal ({S / 1e3:.0f}k)")
        ax.set(xlabel=xl, ylabel=f"expected candidates / {unit}")
        ax.set_ylim(0, None); ts.headroom(ax, 1.5)
        if x is xm:
            ax.axvspan(5400, 5900, color="0.85", alpha=0.5, lw=0, zorder=0)
        ax.legend(loc="upper left", bbox_to_anchor=(0, 0.84), fontsize=10)
        ts.label(ax, sub=rf"toy model, {ts.LUMI}, $\alpha_\gamma={fi['alpha_gen_for_toys']:.2f}$; 4.7–6.5 GeV")
    ts.save(fig, "feeddown_model_components.png", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", type=Path, default=INPUTS)
    ap.add_argument("--output-dir", type=Path, default=ts.FIGDIR)
    args = ap.parse_args()
    fi = json.loads((args.inputs / "fit_inputs.json").read_text())
    fd = json.loads((args.inputs / "feeddown/feeddown_lambda_eta.json").read_text())
    shapes(fd, args.output_dir); components(fi, fd, args.output_dir)


if __name__ == "__main__":
    main()
