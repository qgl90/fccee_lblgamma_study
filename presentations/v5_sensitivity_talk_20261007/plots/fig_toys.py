#!/usr/bin/env python3
"""Talk figures for the alpha_gamma toy study: acceptance, closure, background shapes, toys.

Redraws, in the common talk style (talk_style.py), the figures previously made as
RooFit canvases or ad-hoc matplotlib by the scripts in rootfit_mh/studies/ and
rootfit_mh/studies/fccee_v5_shapes/. No fit is redone here: every curve is the
macro's PDF evaluated in numpy with the parameters stored by those scripts
  dGoverdctPSigPdf   (1 - alphaG * 0.754 * x) * Legendre-4 acceptance (c1P..c4P)
  RooCrystalBall     double-sided Crystal Ball (massBCB, sigmaCB, alphaL/R, nL/R)
  RooExponential     exp(k m), m in MeV
  RooPolynomial      1 + aP1 x + ... + aP4 x^4
each normalised numerically over the observable range. Data points are rebuilt
from the same Stage-2 table cache and selection functions (scan_v5_stage2_fom),
the cached generator-level angles, and the macro's single-toy sample.

Inputs (frozen):
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow/
      fit_inputs.json, Lb2LG_ForGeneration.input
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684/acceptance_by_stage/acceptance_by_stage.json
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_gaussian_bkgangle0p9/generator_closure/
      generator_level_closure.json, generated_angles_{physics,phsp}.npy
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_gaussian_bkgangle0p9/background_checks/
      background_shape_vs_score.json, poly4_vs_background.json (cross-checks only)
  /tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007/dscb_lambda3_arm_narrow/
      toys_merged.root, toy_summary.json, plots/Toys_Results.{txt,output}
  /tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables/ (Stage-2 table cache)

Usage: myenv/run python presentations/v5_sensitivity_talk_20261007/plots/fig_toys.py [--only NAME ...] [--gallery]
--gallery makes the backup figures gal_toy_*.png and figures/gallery_toys.json (title/caption per figure):
per-scenario acceptance and closure, per-toy-set fit/pull distributions, sigma vs generated alpha_gamma,
Lambda eta feed-down toys (toys_with_feeddown.py outputs) and sigma per configuration.
"""
import argparse
import json
from pathlib import Path
import re
import sys
import time

import matplotlib.colors
import matplotlib.ticker
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import talk_style as ts  # noqa: E402
from talk_style import COLORS, LABELS, plt  # noqa: E402

REPO = ts.REPO
sys.path.insert(0, str(REPO / "studies/reconstruction"))
sys.path.insert(0, str(REPO / "rootfit_mh/studies/fccee_v5_shapes"))
import scan_v5_stage2_fom as scan  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402
from background_shape_vs_score import slope_fit  # noqa: E402

SH = REPO / "rootfit_mh/studies/fccee_v5_shapes"
INPUTS = SH / "out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow"
ACC_STAGE = SH / "out_score0p99684/acceptance_by_stage/acceptance_by_stage.json"
GEN = SH / "out_score0p99684_gaussian_bkgangle0p9/generator_closure"
BKG_CHECKS = SH / "out_score0p99684_gaussian_bkgangle0p9/background_checks"
TOYS = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007/dscb_lambda3_arm_narrow")
CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables")
PLOT_CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/talk_plot_cache")
SCEN, CUT, SHAPE_CUT = "lambda3_arm_narrow", 0.99684, 0.9
ALPHA_L = 0.754
MLO, MHI = 4700., 6500.
WINDOW = (5387., 5852.)  # signal region of the macro (plotTheFitPaper)
SEL = "Baseline selection"
SCEN_NAMES = {"baseline": "Stage 1 window (±12.5 MeV)", "lambda3": r"+ $|\Delta m(p\pi)|\leq3$ MeV",
              "lambda3_arm_narrow": "+ narrow Armenteros veto (baseline)", "lambda3_arm_broad": "+ broad Armenteros veto",
              "lambda3_arm_narrow_pi0": r"baseline + $\pi^0$ veto", "lambda3_arm_narrow_pi0eta": r"baseline + $\pi^0$, $\eta$ vetoes"}
CHECKS = []


def check(name, ours, ref, tol):
    ok = abs(ours - ref) <= tol
    CHECKS.append((name, ours, ref, ok))
    print(f"  check {name}: {ours:.6g} vs {ref:.6g} {'ok' if ok else 'MISMATCH'}")


# ---------------------------------------------------------------- PDFs (numpy)
def norm(f, lo, hi, n=20001):
    x = np.linspace(lo, hi, n)
    return np.trapezoid(f(x), x)


def acceptance(x, c):
    """Legendre-4 efficiency of dGoverdctPSigPdf, unnormalised (c = c1P..c4P)."""
    l1, l2, l3, l4 = c
    ln = 1. - 0.5 * l2 + 3. / 8. * l4
    return 1. + (l1 * x + (1.5 * l2 - 30. / 8. * l4) * x**2 + 2.5 * l3 * x**3 + 35. / 8. * l4 * x**4) / ln


def sig_angle(c, alpha):
    f = lambda x: (1. - alpha * ALPHA_L * x) * acceptance(x, c)  # noqa: E731
    n = norm(f, -1., 1.)
    return lambda x: f(x) / n


def dscb(p):
    m0, s, aL, nL, aR, nR = (p[k] for k in ("massBCB", "sigmaCB", "alphaLCB", "nL", "alphaRCB", "nR"))

    def f(x):
        t = (np.asarray(x, float) - m0) / s
        out = np.exp(-0.5 * t**2)
        lo, hi = t < -aL, t > aR
        out[lo] = (nL / aL)**nL * np.exp(-0.5 * aL**2) * (nL / aL - aL - t[lo])**(-nL)
        out[hi] = (nR / aR)**nR * np.exp(-0.5 * aR**2) * (nR / aR - aR + t[hi])**(-nR)
        return out
    n = norm(f, MLO, MHI)
    return lambda x: f(x) / n


def gauss(mu, s):
    f = lambda x: np.exp(-0.5 * ((x - mu) / s)**2)  # noqa: E731
    n = norm(f, MLO, MHI)
    return lambda x: f(x) / n


def expo(k):
    n = (np.exp(k * MHI) - np.exp(k * MLO)) / k
    return lambda x: np.exp(k * x) / n


def poly4(a):
    f = lambda x: 1. + a[0] * x + a[1] * x**2 + a[2] * x**3 + a[3] * x**4  # noqa: E731
    n = norm(f, -1., 1.)
    return lambda x: f(x) / n


def binned(pdf, edges, n=400):
    """Bin integrals of a normalised pdf (Simpson-like fine sampling per bin)."""
    out = np.empty(len(edges) - 1)
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        x = np.linspace(a, b, 21)
        out[i] = np.trapezoid(pdf(x), x)
    return out


def chi2(h, mu, err=None):
    err = np.sqrt(np.maximum(mu, 1e-12)) if err is None else err
    keep = err > 0
    return float((((h - mu)[keep] / err[keep])**2).sum()), int(keep.sum())


# ---------------------------------------------------------------- inputs
_FRAMES = {}


def frame(sample):
    if sample not in _FRAMES:
        _FRAMES[sample] = tables.load_sample(sample, workers=32, cache_dir=CACHE)
    return _FRAMES[sample]


def mask(f, scenario, cut, kind):
    """Same as derive_fit_inputs.mask (that module imports ROOT at load time)."""
    m = scan.selected(f, scenario) & (f.v5_bdt_score > cut).to_numpy()
    if kind == "signal":
        m &= (f.lb_truth_matched == 1).to_numpy()
    elif kind == "background":
        m &= (f.lb_truth_matched != 1).to_numpy()
    return m


def heldout(sample):
    f, info = frame(sample)
    if sample not in tables.TRAINED:
        return np.ones(len(f), bool), 1.0
    fr = info["split_fraction"]
    return f.v5_bdt_split.isin([1, 2]).to_numpy(), fr["1"] + fr["2"]


def background(cut, scenario=SCEN, lo=4.7, hi=6.5, samples=scan.BG):
    """Non-matched Zqq, validation + test: mass [MeV], cos theta_p, weight (scaled to all events), sample."""
    parts = []
    for b in samples:
        f, _ = frame(b)
        keep, frac = heldout(b)
        m = mask(f, scenario, cut, "background") & keep & f.lb_mass.between(lo, hi).to_numpy()
        parts.append(pd.DataFrame({"m": 1000. * f.lb_mass.to_numpy()[m], "ct": f.lb_cos_theta_p.to_numpy()[m],
                                   "w": f.weight.to_numpy()[m] / frac, "sample": b}))
    return pd.concat(parts, ignore_index=True)


def fit_inputs():
    return json.loads((INPUTS / "fit_inputs.json").read_text())


def read_input(path):
    """Parameter values of a macro .input file."""
    out = {}
    for line in Path(path).read_text().splitlines():
        mm = re.match(r"\s*(\w+)\s*=\s*([-+\d.eE]+)", line)
        if mm:
            out[mm.group(1)] = float(mm.group(2))
    return out


def toy_sample():
    PLOT_CACHE.mkdir(parents=True, exist_ok=True)
    src = TOYS / "plots/Toys_Results.txt"
    cache = PLOT_CACHE / "toy0_dscb_lambda3_arm_narrow_alpha0p82.npy"
    if cache.exists() and cache.stat().st_mtime > src.stat().st_mtime:
        return np.load(cache)
    arr = pd.read_csv(src, sep=r"\s+", header=None, usecols=[0, 1], engine="c").to_numpy(np.float64)
    np.save(cache, arr)
    return arr


def macro_fit():
    out = {}
    for line in (TOYS / "plots/Toys_Results.output").read_text().splitlines():
        mm = re.match(r"Toy 0 Fitted (\w+) = ([-\d.e+]+) \+/- ([-\d.e+]+)", line)
        if mm:
            out[mm.group(1)] = (float(mm.group(2)), float(mm.group(3)))
    return out


# ---------------------------------------------------------------- drawing helpers
def with_pulls(figsize=ts.SINGLE, ncols=1):
    fig = plt.figure(figsize=(figsize[0], figsize[1] * 1.25))
    gs = fig.add_gridspec(2, ncols, height_ratios=[3.2, 1], hspace=0.06, wspace=0.28)
    axes = [(fig.add_subplot(gs[0, i]), None) for i in range(ncols)]
    axes = [(a, fig.add_subplot(gs[1, i], sharex=a)) for i, (a, _) in enumerate(axes)]
    for a, _ in axes:
        a.tick_params(labelbottom=False)
    return fig, axes


def pull_panel(axp, edges, h, mu, xlabel, err=None):
    err = np.sqrt(np.maximum(h, 1)) if err is None else np.where(err > 0, err, 1)
    p = (h - mu) / err
    axp.stairs(p, edges, fill=True, color="0.6")
    axp.axhline(0, color="black", lw=0.8)
    for y in (-2, 2):
        axp.axhline(y, color="0.5", lw=0.6, ls=":")
    axp.set(xlabel=xlabel, ylabel="Pull", ylim=(-4.5, 4.5))


def infobox(ax, lines, loc="upper right", fontsize=10, y=None):
    x, ha = (0.97, "right") if "right" in loc else (0.03, "left")
    y0, va = (0.96, "top") if "upper" in loc else (0.04, "bottom")
    y = y0 if y is None else y
    ax.text(x, y, "\n".join(lines), transform=ax.transAxes, ha=ha, va=va, fontsize=fontsize,
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": "0.7", "alpha": 0.92})


def num(v):
    """Expected yield as a short mathtext number, e.g. 5.9e5 -> 5.9x10^5."""
    m, e = f"{v:.2g}".split("e") if "e" in f"{v:.2g}" else (f"{v / 10**int(np.log10(v)):.2g}", str(int(np.log10(v))))
    return rf"${m}\times10^{{{int(e)}}}$"


def sci(ax):
    """x10^3-style offset on large counts so tick labels stay short."""
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3), useMathText=True)


CT_LABEL = r"$\cos\theta_p$"
M_LABEL = r"$m(p\pi^-\gamma)$ [MeV/$c^2$]"


# ---------------------------------------------------------------- figures
def fig_acceptance_by_stage():
    d = json.loads(ACC_STAGE.read_text())
    edges = np.array(d["bins"]); c = 0.5 * (edges[1:] + edges[:-1]); flat = d["n_generated"] / (len(edges) - 1)
    names = ["Stage 1 (offline region)", "+ BDT score > 0.4", f"+ BDT score > {CUT}", r"+ $|\Delta m(p\pi)|\leq3$ MeV",
             "+ narrow Armenteros veto"]
    cols = ["#9e9e9e", "#6baed6", COLORS["zbb"], COLORS["zss"], COLORS["signal"]]
    fig, ((a1, a2)) = plt.subplots(2, 1, figsize=(7.2, 7.4), sharex=True, gridspec_kw={"height_ratios": [3, 2], "hspace": 0.06})
    prev = None
    for s, lab, col in zip(d["steps"], names, cols):
        eff = np.array(s["efficiency_per_bin"]); n = eff * flat
        a1.errorbar(c, eff, yerr=np.sqrt(n) / flat, xerr=0.05, fmt="o", ms=4, color=col,
                    label=f"{lab}: {100 * s['total_efficiency']:.1f}%")
        a1.plot(c, eff, color=col, lw=1, alpha=0.6)
        if prev is not None:
            r = n / prev
            a2.errorbar(c, r, yerr=r * np.sqrt(1. / np.maximum(n, 1) - 1. / np.maximum(prev, 1)).clip(0), xerr=0.05,
                        fmt="o", ms=4, color=col, label=lab)
            a2.plot(c, r, color=col, lw=1, alpha=0.6)
        prev = n
    a1.set(ylabel="Efficiency per generated decay", ylim=(0, 0.75))
    ts.label(a1, sub=r"$\Lambda_b\to\Lambda\gamma$ PHSP, truth-matched, true $\cos\theta_p$")
    a1.legend(loc="lower center", fontsize=10, ncol=1)
    a2.axhline(1, color="0.5", lw=0.8, ls=":")
    a2.set(xlabel=r"true $\cos\theta_p$", ylabel="Ratio to previous step", ylim=(0.55, 1.08), xlim=(-1, 1))
    ts.save(fig, "toy_acceptance_by_stage.png")
    check("acceptance_by_stage final max/min", d["steps"][-1]["max_over_min"], 1.51, 0.01)


def fig_alpha_vs_costhetap():
    f, _ = frame("phsp")
    m = (f.lb_truth_matched == 1).to_numpy() & scan.selected(f, "lambda3") & (f.v5_bdt_score > CUT).to_numpy()
    box = scan.BOXES["narrow"]
    fig, ax = plt.subplots(figsize=ts.SQUARE)
    h = ax.hist2d(f.lb_truth_cos_theta_p.to_numpy()[m], np.abs(f.arm_alpha.to_numpy()[m]), bins=[40, 60],
                  range=[[-1, 1], [0.4, 1.0]], cmap="viridis", cmin=1, norm=matplotlib.colors.LogNorm())
    fig.colorbar(h[3], ax=ax, label="Candidates / bin", pad=0.02)
    for y in (box["abs_alpha_min"], box["abs_alpha_max"]):
        ax.axhline(y, color="white", ls="--", lw=1.8)
    ax.text(0.97, box["abs_alpha_max"] + 0.008, r"narrow veto $|\alpha|$ band (with $0.09\leq q_T\leq0.11$ GeV)",
            ha="right", va="bottom", fontsize=9.5, color="white", transform=ax.get_yaxis_transform())
    ax.set(xlabel=r"true $\cos\theta_p$", ylabel=r"Armenteros $|\alpha|$", ylim=(0.4, 1.08))
    ts.label(ax, sub=r"PHSP signal, before the Armenteros veto")
    ts.save(fig, "toy_alpha_vs_costhetap.png")


def fig_acceptance_fit(fi=None, scen=SCEN, out="toy_acceptance_fit.png", sel=SEL):
    fi = fi or fit_inputs(); a = fi["acceptance"]
    c = [a[f"c{i}P"][0] for i in range(1, 5)]
    f, _ = frame("phsp")
    m = mask(f, scen, CUT, "signal")
    reco, true = f.lb_cos_theta_p.to_numpy()[m], f.lb_truth_cos_theta_p.to_numpy()[m]
    check(f"acceptance n_candidates {scen}", m.sum(), a["n_candidates"], 0)
    edges = np.linspace(-1, 1, 101); n = len(reco)
    h, _ = np.histogram(reco, edges); ht, _ = np.histogram(true, edges)
    pdf = sig_angle(c, 0.)
    mu = n * binned(pdf, edges)
    x2, nb = chi2(h, mu, np.sqrt(h))
    check(f"acceptance chi2/ndf (100 bins) {scen}", x2 / (nb - 4), a["chi2_ndf_100bins"], 0.05)
    fig, [(ax, axp)] = with_pulls()
    ts.points(ax, edges, h, label="PHSP selected, reconstructed")
    ax.stairs(ht, edges, color=COLORS["zbb"], lw=1.3, ls="--", label=r"same candidates, true $\cos\theta_p$")
    xs = np.linspace(-1, 1, 400)
    ax.plot(xs, n * 0.02 * pdf(xs), color=COLORS["fit"], label=r"Legendre-4 fit ($\alpha_\gamma=0$)")
    ax.set(ylabel="Candidates / 0.02", ylim=(0, h.max() * 1.55), xlim=(-1, 1))
    ts.label(ax, sub=r"$\Lambda_b\to\Lambda\gamma$ PHSP, " + (sel.lower() if sel == SEL else sel))
    ax.legend(loc="lower center", fontsize=10)
    infobox(ax, [f"$c_{i}$ = {a[f'c{i}P'][0]:+.3f} ± {a[f'c{i}P'][1]:.3f}" for i in range(1, 5)]
            + [rf"$\chi^2$/ndf = {x2:.0f}/{nb - 4}"], fontsize=9.5)
    pull_panel(axp, edges, h, mu, r"reconstructed $\cos\theta_p$")
    ts.save(fig, out)


def fig_closure(fi=None, scen=SCEN, out="toy_closure.png", sel=SEL):
    fi = fi or fit_inputs(); a = fi["acceptance"]; cl = fi["closure_helamp"]
    c = [a[f"c{i}P"][0] for i in range(1, 5)]
    f, _ = frame("signal")
    keep, _ = heldout("signal")
    m = mask(f, scen, CUT, "signal") & keep
    check(f"closure n_candidates {scen}", m.sum(), cl["n_candidates"], 0)
    x = f.lb_cos_theta_p.to_numpy()[m]; n = len(x)
    edges = np.linspace(-1, 1, 101)
    h, _ = np.histogram(x, edges)
    pdf = sig_angle(c, cl["alphaG"][0]); mu = n * binned(pdf, edges)
    x2, nb = chi2(h, mu, np.sqrt(h))
    fig, [(ax, axp)] = with_pulls()
    ts.points(ax, edges, h, label=r"HELAMP selected (val.+test)")
    xs = np.linspace(-1, 1, 400)
    ax.plot(xs, n * 0.02 * pdf(xs), color=COLORS["fit"], label=r"fit: $(1-\alpha_\gamma\alpha_\Lambda\cos\theta_p)\,\varepsilon$")
    ax.plot(xs, n * 0.02 * sig_angle(c, 0.)(xs), color="0.4", ls="--", lw=1.4, label=r"acceptance only ($\alpha_\gamma=0$)")
    ax.set(ylabel="Candidates / 0.02", ylim=(0, h.max() * 1.6), xlim=(-1, 1))
    ts.label(ax, sub=r"$\Lambda_b\to\Lambda\gamma$ HELAMP, " + (sel.lower() if sel == SEL else sel))
    ax.legend(loc="lower left", fontsize=10)
    infobox(ax, [rf"$\alpha_\gamma$ = {cl['alphaG'][0]:.4f} ± {cl['alphaG'][1]:.4f}",
                 rf"expected 0.642/0.754 = {cl['expected_abs']:.3f}", rf"$\chi^2$/ndf = {x2:.0f}/{nb - 1}"], fontsize=9.5)
    pull_panel(axp, edges, h, mu, r"reconstructed $\cos\theta_p$")
    ts.save(fig, out)


def fig_signal_mass():
    fi = fit_inputs(); sm = {k: v[0] for k, v in fi["signal_mass"].items() if k != "status"}
    g = fi["signal_mass_gaussian"]
    f, _ = frame("signal")
    keep, _ = heldout("signal")
    m = mask(f, SCEN, CUT, "signal") & keep
    x = 1000. * f.lb_mass.to_numpy()[m]; n = len(x)
    edges = np.linspace(MLO, MHI, 181)
    h, _ = np.histogram(x, edges)
    p_cb, p_g = dscb(sm), gauss(g["mean"][0], g["sigma"][0])
    mu, mug = n * binned(p_cb, edges), n * binned(p_g, edges)
    x2, nb = chi2(h, mu, np.sqrt(h)); x2g, _ = chi2(h, mug, np.sqrt(h))
    check("Gaussian chi2/ndf (180 bins)", x2g / (nb - 2), g["chi2_ndf_180bins"], 3.0)
    fig, [(ax, axp)] = with_pulls()
    ts.points(ax, edges, h, label="HELAMP (val.+test)")
    xs = np.linspace(MLO, MHI, 900)
    ax.plot(xs, n * 10. * p_cb(xs), color=COLORS["fit"], label="DSCB (used in toys)")
    ax.plot(xs, n * 10. * p_g(xs), color=COLORS["zbb"], ls="--", lw=1.4, label="Gaussian (earlier toys)")
    ax.set_yscale("log"); ax.set(ylabel=r"Candidates / 10 MeV/$c^2$", xlim=(MLO, MHI), ylim=(0.5, h.max() * 3000))
    ts.label(ax, sub=r"$\Lambda_b\to\Lambda\gamma$ HELAMP, " + SEL.lower())
    ax.legend(loc="upper right", fontsize=10, bbox_to_anchor=(1.0, 0.83))
    infobox(ax, [rf"$\mu$ = {sm['massBCB']:.1f} MeV, $\sigma$ = {sm['sigmaCB']:.1f} MeV",
                 rf"$\alpha_L$ = {sm['alphaLCB']:.2f}, $\alpha_R$ = {sm['alphaRCB']:.2f}, $n_{{L,R}}$ at limit 100",
                 rf"$\chi^2$/ndf: DSCB {x2 / (nb - 6):.1f}, Gaussian {x2g / (nb - 2):.0f}"], loc="upper left", fontsize=9.5, y=0.80)
    pull_panel(axp, edges, h, mu, M_LABEL)
    axp.set_ylim(-12, 12); axp.set_ylabel("Pull (DSCB)")
    ts.save(fig, "toy_signal_mass_dscb.png")


def fig_bkg_vs_score():
    ref = json.loads((BKG_CHECKS / "background_shape_vs_score.json").read_text())
    rs = {r["score_cut"]: r for r in ref["mass_slope_vs_score"]}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=ts.WIDE)
    edges = np.linspace(-1, 1, 11); c = 0.5 * (edges[1:] + edges[:-1])
    me = np.linspace(4.7, 6.5, 37)
    cols = {0.5: "#9e9e9e", 0.9: COLORS["zbb"], 0.99: COLORS["zcc"], CUT: COLORS["signal"]}
    for i, (cut, col) in enumerate(cols.items()):
        d = background(cut)
        k, e = slope_fit(d.m.to_numpy(), d.w.to_numpy())
        check(f"mass slope score>{cut} [/GeV]", 1000 * k, rs[cut]["slope_per_gev"], 0.02)
        hm, _ = np.histogram(d.m / 1000., me, weights=d.w)
        lab = f"BDT > {cut}: {len(d)} MC"
        a2.stairs(hm / hm.sum() / 0.05, me, color=col, lw=1.8, label=f"{lab}, slope {1000 * k:+.2f} ± {1000 * e:.2f} /GeV")
        if cut >= 0.9:
            h, _ = np.histogram(d.ct, edges, weights=d.w); h2, _ = np.histogram(d.ct, edges, weights=d.w**2)
            nn = h.sum() * 0.2
            a1.errorbar(c + (i - 2) * 0.015, h / nn, yerr=np.sqrt(h2) / nn, xerr=0.1, fmt="o", ms=4, color=col, label=lab)
    a1.axhline(0.5, color="0.5", ls=":", lw=0.8)
    a1.set(xlabel=r"$\cos\theta_p$ (4.7–6.5 GeV/$c^2$)", ylabel="Normalised density", ylim=(0, 1.05), xlim=(-1, 1))
    ts.label(a1, sub=r"$Z\to q\bar q$ non-matched, $\Lambda\pm3$ MeV + narrow Arm. veto")
    a1.legend(loc="lower center", fontsize=10)
    a2.set(xlabel=r"$m(p\pi^-\gamma)$ [GeV/$c^2$]", ylabel=r"Normalised density [(GeV/$c^2$)$^{-1}$]", xlim=(4.7, 6.5))
    a2.set_ylim(0, 2.75)
    ts.label(a2, sub="the BDT sculpts the background mass")
    a2.legend(loc="upper right", fontsize=10, bbox_to_anchor=(1.0, 0.84))
    ts.save(fig, "toy_bkg_vs_score.png")


def fig_bkg_angle_by_region():
    ref = json.loads((BKG_CHECKS / "background_shape_vs_score.json").read_text())["angle_by_mass_region"]
    edges = np.linspace(-1, 1, 11); c = 0.5 * (edges[1:] + edges[:-1])
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    regions = (((4.7, 5.4), "low sideband 4.7–5.4 GeV", COLORS["zbb"], "low sideband 4.7–5.4"),
               ((5.4, 5.9), "signal window 5.4–5.9 GeV", COLORS["signal"], "signal window 5.4–5.9"),
               ((5.9, 6.5), "high sideband 5.9–6.5 GeV", COLORS["zcc"], "high sideband 5.9–6.5"))
    for i, ((lo, hi), lab, col, key) in enumerate(regions):
        d = background(SHAPE_CUT, lo=lo, hi=hi)
        h, _ = np.histogram(d.ct, edges, weights=d.w); h2, _ = np.histogram(d.ct, edges, weights=d.w**2)
        check(f"angle region {key} raw MC", len(d), ref[key]["raw_mc"], 0)
        nn = h.sum() * 0.2
        ax.errorbar(c + (i - 1) * 0.02, h / nn, yerr=np.sqrt(h2) / nn, xerr=0.1, fmt="o", ms=4, color=col, label=f"{lab} ({len(d)} MC)")
    d = background(SHAPE_CUT)
    h, _ = np.histogram(d.ct, edges, weights=d.w)
    ax.stairs(h / (h.sum() * 0.2), edges, color="black", lw=1.4, label=f"full fit range ({len(d)} MC)")
    ax.set(xlabel=CT_LABEL, ylabel="Normalised density", ylim=(0, 1.1), xlim=(-1, 1))
    ts.label(ax, sub=rf"$Z\to q\bar q$ non-matched, BDT > {SHAPE_CUT}, $\Lambda\pm3$ MeV + narrow Arm.")
    ax.legend(loc="lower center", fontsize=10)
    ts.save(fig, "toy_bkg_angle_by_region.png")


def fig_poly4_vs_background():
    ref = json.loads((BKG_CHECKS / "poly4_vs_background.json").read_text())
    bs = fit_inputs()["background_shape"]
    pdf = poly4([bs[f"aP{i}"][0] for i in range(1, 5)])
    edges = np.linspace(-1, 1, 11); c = 0.5 * (edges[1:] + edges[:-1]); xs = np.linspace(-1, 1, 300)
    fig, axes = plt.subplots(1, 2, figsize=ts.WIDE, sharey=True)
    for ax, samples, tag, sub in ((axes[0], scan.BG, "zbb+zcc+zss", r"$Z\to b\bar b+c\bar c+s\bar s$ non-matched (weighted)"),
                                  (axes[1], ("zbb",), "zbb", r"$Z\to b\bar b$ non-matched only")):
        ax.plot(xs, pdf(xs), color="black", lw=2, label=rf"toy model: poly4 fitted at BDT > {SHAPE_CUT} (mixture)")
        for i, (cut, col) in enumerate(((SHAPE_CUT, COLORS["zbb"]), (0.99, COLORS["zcc"]), (CUT, COLORS["signal"]))):
            d = background(cut, samples=samples)
            h, _ = np.histogram(d.ct, edges, weights=d.w); h2, _ = np.histogram(d.ct, edges, weights=d.w**2)
            nn = h.sum() * 0.2; y, e = h / nn, np.sqrt(h2) / nn
            mu = binned(pdf, edges) / 0.2
            x2 = float((((y - mu) / e)**2).sum())
            r = ref[f"{tag}@{cut}"]
            check(f"poly4 chi2 {tag}@{cut}", x2, r["chi2"], 0.05); check(f"poly4 raw {tag}@{cut}", len(d), r["raw"], 0)
            ax.errorbar(c + (i - 1) * 0.02, y, yerr=e, xerr=0.1, fmt="o", ms=4, color=col,
                        label=rf"BDT > {cut}: {len(d)} MC, $\chi^2$/ndf {x2:.1f}/9")
        ax.set(xlabel=r"$\cos\theta_p$ (4.7–6.5 GeV/$c^2$)", ylim=(0, 1.1), xlim=(-1, 1))
        ts.label(ax, sub=sub)
        ax.legend(loc="lower center", fontsize=9.5)
    axes[0].set_ylabel("Normalised density")
    ts.save(fig, "toy_poly4_vs_background.png")


def fig_toy_fit_example():
    gen = read_input(TOYS / "plots/Lb2LG_ForGeneration.input")
    fit = macro_fit()
    p = dict(gen); p.update({k: v[0] for k, v in fit.items()})
    arr = toy_sample(); n = len(arr)
    c = [p[f"c{i}P"] for i in range(1, 5)]
    ms, mc = dscb(p), expo(p["CombSlopenCombBkg"])
    as_, ac = sig_angle(c, p["alphaG"]), poly4([p[f"aP{i}"] for i in range(1, 5)])
    fs = p["fSig"]
    xw = np.linspace(*WINDOW, 4001)
    fsw, fcw = np.trapezoid(ms(xw), xw), np.trapezoid(mc(xw), xw)
    inwin = (arr[:, 0] >= WINDOW[0]) & (arr[:, 0] <= WINDOW[1])
    me = np.linspace(MLO, MHI, 61); ce = np.linspace(-1, 1, 41)
    panels = [(arr[:, 0], me, ms, mc, n * fs, n * (1 - fs), M_LABEL, "full fit range", r"Candidates / 30 MeV/$c^2$"),
              (arr[:, 1], ce, as_, ac, n * fs, n * (1 - fs), CT_LABEL, r"$4.7<m<6.5$ GeV/$c^2$", "Candidates / 0.05"),
              (arr[inwin, 1], ce, as_, ac, n * fs * fsw, n * (1 - fs) * fcw, CT_LABEL,
               rf"signal region ${WINDOW[0] / 1000:.3f}<m<{WINDOW[1] / 1000:.3f}$ GeV/$c^2$", "Candidates / 0.05")]
    fig, axes = with_pulls(figsize=(16.5, 4.8), ncols=3)
    for (ax, axp), (x, edges, sp, cp, ns, nc, xl, rng, yl) in zip(axes, panels):
        h, _ = np.histogram(x, edges)
        mus, muc = ns * binned(sp, edges), nc * binned(cp, edges)
        x2, nb = chi2(h, mus + muc, np.sqrt(h))
        bw = edges[1] - edges[0]; xs = np.linspace(edges[0], edges[-1], 500)
        ts.points(ax, edges, h, label=f"toy data ({len(x):,} events)")
        ax.fill_between(xs, 0, nc * bw * cp(xs), color=COLORS["comb"], alpha=0.25, lw=0, label="combinatorial (exp × poly4)")
        ax.plot(xs, ns * bw * sp(xs), color=COLORS["signal"], ls="--", lw=1.6,
                label=r"signal (DSCB × $(1-\alpha_\gamma\alpha_\Lambda\cos\theta_p)\,\varepsilon$)")
        ax.plot(xs, ns * bw * sp(xs) + nc * bw * cp(xs), color="black", lw=1.6, label="total fit")
        ax.set(ylabel=yl, xlim=(edges[0], edges[-1]), ylim=(0, 1.3 * h.max()))
        sci(ax)
        ts.label(ax, sub=rng)
        infobox(ax, [rf"$\chi^2$/ndf = {x2:.0f}/{nb - 3}"], loc="upper right", fontsize=10)
        pull_panel(axp, edges, h, mus + muc, xl)
    hl = axes[0][0].get_legend_handles_labels()
    fig.legend(*hl, loc="upper center", ncol=4, fontsize=11, bbox_to_anchor=(0.5, 0.995), frameon=False)
    a, f = fit["alphaG"], fit["fSig"]
    fig.suptitle(rf"One toy ($N$ = {n:,}), macro fit: $\alpha_\gamma$ = {a[0]:.4f} ± {a[1]:.4f} (generated {gen['alphaG']:.2f}),  "
                 rf"$f_{{\rm sig}}$ = {f[0]:.4f} ± {f[1]:.4f} (generated {gen['fSig']:.4f})", fontsize=13, y=1.05)
    ts.save(fig, "toy_fit_example.png")
    (PLOT_CACHE / "toy_fit_example.json").write_text(json.dumps({"macro_fit": fit, "generated": gen, "n_events": n,
                                                                  "window_fractions": [fsw, fcw]}, indent=1))


def fig_toy_pulls():
    import uproot
    t = uproot.open(TOYS / "toys_merged.root")["treeToys"].arrays(library="np")
    s = json.loads((TOYS / "toy_summary.json").read_text())
    n = len(t["alphaG_Fit"]); a = s["alphaG"]
    check("toys alphaG sigma", t["alphaG_Err"].mean(), a["mean_error"], 1e-6)
    check("toys alphaG pull width", t["alphaG_Pull"].std(ddof=1), a["pull_width"], 1e-6)
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    ax = axes[0]
    ax.hist(t["alphaG_Fit"], 12, histtype="stepfilled", color=COLORS["signal"], alpha=0.35, ec=COLORS["signal"], lw=1.5,
            label=f"{n} toys: mean {a['mean_fit']:.4f}, RMS {a['rms_fit']:.4f}")
    ax.axvline(a["generated"], color="black", ls="--", lw=1.4, label=rf"generated $\alpha_\gamma$ = {a['generated']:.2f}")
    ax.set(xlabel=r"fitted $\alpha_\gamma$", ylabel="Toys / bin"); ts.headroom(ax, 1.9)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ts.label(ax, sub=SEL + ", DSCB signal")
    ax.legend(loc="upper left", fontsize=10, bbox_to_anchor=(0.0, 0.84))
    ax = axes[1]
    ax.hist(1e3 * t["alphaG_Err"], 12, histtype="stepfilled", color=COLORS["zbb"], alpha=0.35, ec=COLORS["zbb"], lw=1.5,
            label=rf"mean {a['mean_error']:.4f} ({100 * a['mean_error'] / a['generated']:.2f}%); RMS of fits {a['rms_fit']:.4f}")
    ax.set(xlabel=r"fitted uncertainty $\sigma(\alpha_\gamma)$ [$10^{-3}$]", ylabel="Toys / bin"); ts.headroom(ax, 1.9)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ts.label(ax, sub="per-toy uncertainty from the fit")
    ax.legend(loc="upper left", fontsize=10, bbox_to_anchor=(0.0, 0.84))
    ax = axes[2]; edges = np.linspace(-4, 4, 17); xs = np.linspace(-4, 4, 300)
    for v, col, lab in (("alphaG", COLORS["signal"], r"$\alpha_\gamma$"), ("fSig", COLORS["zbb"], r"$f_{\rm sig}$")):
        st = s[v]
        ax.hist(t[f"{v}_Pull"], edges, histtype="step", color=col, lw=1.8,
                label=rf"{lab}: {st['pull_mean']:+.2f}±{st['pull_mean_error']:.2f}, width {st['pull_width']:.2f}±{st['pull_width_error']:.2f}")
    ax.plot(xs, n * 0.5 * np.exp(-xs**2 / 2) / np.sqrt(2 * np.pi), color="black", ls=":", lw=1.4, label=r"$\mathcal{N}(0,1)$")
    ax.set(xlabel="Pull = (fit − generated)/error", ylabel="Toys / 0.5", xlim=(-4, 4)); ts.headroom(ax, 1.9)
    ts.label(ax, sub="pulls: mean, width")
    ax.legend(loc="upper left", fontsize=10, bbox_to_anchor=(0.0, 0.84))
    fig.tight_layout(w_pad=1.5)
    ts.save(fig, "toy_pulls.png")


def fig_toy_vs_expectation():
    fi = fit_inputs()
    arr = toy_sample()
    names = {"zbb": LABELS["zbb"] + " non-matched", "zcc": LABELS["zcc"] + " non-matched", "zss": LABELS["zss"] + " non-matched",
             "signal": LABELS["signal"] + " (HELAMP)"}
    fig, axes = plt.subplots(1, 2, figsize=ts.WIDE)
    for ax, col, edges, xlabel, yl, scale in ((axes[0], 0, np.linspace(MLO, MHI, 37), M_LABEL, r"Candidates / 50 MeV/$c^2$", 1000.),
                                              (axes[1], 1, np.linspace(-1, 1, 21), r"$\cos\theta_p$ (4.7–6.5 GeV/$c^2$)", "Candidates / 0.1", None)):
        comps = {}
        for s in ("zss", "zcc", "zbb", "signal"):
            f, _ = frame(s)
            keep, frac = heldout(s)
            m = mask(f, SCEN, CUT, "signal" if s == "signal" else "background") & keep & f.lb_mass.between(4.7, 6.5).to_numpy()
            x = 1000. * f.lb_mass.to_numpy()[m] if col == 0 else f.lb_cos_theta_p.to_numpy()[m]
            comps[s] = np.histogram(x, edges, weights=f.weight.to_numpy()[m] / frac)[0]
        feed = np.zeros(len(edges) - 1)
        for s in ("lambda_eta", "lambda_pi0"):
            f, _ = frame(s)
            m = mask(f, SCEN, CUT, "all") & f.lb_mass.between(4.7, 6.5).to_numpy()
            x = 1000. * f.lb_mass.to_numpy()[m] if col == 0 else f.lb_cos_theta_p.to_numpy()[m]
            feed += np.histogram(x, edges, weights=f.weight.to_numpy()[m])[0]
        tot = ts.stack(ax, edges, comps, order=("zss", "zcc", "zbb", "signal"),
                       labels={k: f"{names[k]}: {num(comps[k].sum())}" for k in comps})
        ax.stairs(tot + feed, edges, color=COLORS["lambda_eta"], lw=1.6, ls="--",
                  label=rf"+ $\Lambda\eta$, $\Lambda\pi^0$ feed-down: {num(feed.sum())} (not in toy model)")
        h, _ = np.histogram(arr[:, col], edges)
        ts.points(ax, edges, h, label=f"one generated toy ({len(arr):,} candidates)")
        if col == 0:
            S, B = fi["yields_fit_range"]["signal"], fi["yields_fit_range"]["background_total_conservative"]
            check("expected S+B vs toy N", comps["signal"].sum() + sum(comps[k].sum() for k in scan.BG), S + B, 1.0)
            check("toy N vs nData", len(arr), round(S + B), 1)
        ax.set(xlabel=xlabel, ylabel=yl, xlim=(edges[0], edges[-1]), ylim=(0, 1.3 * max(h.max(), (tot + feed).max())))
        sci(ax)
        ts.label(ax, sub=SEL + r", $N_Z=6\times10^{12}$ (MC expectation)")
    hl, lb = axes[0].get_legend_handles_labels()
    order = [lb.index(x) for x in lb if x.startswith("one generated")] + [i for i, x in enumerate(lb) if not x.startswith("one generated")]
    fig.legend([hl[i] for i in order], [lb[i] for i in order], loc="upper center", ncol=3, fontsize=11,
               bbox_to_anchor=(0.5, 0.0), frameon=False)
    fig.tight_layout()
    ts.save(fig, "toy_vs_expectation.png")


def fig_generator(sample):
    d = json.loads((GEN / "generator_level_closure.json").read_text())["generator_level"][sample]
    arr = np.load(GEN / f"generated_angles_{sample}.npy")
    x = arr[:, 1]; n = len(x)
    check(f"generator {sample} decays", n, d["all"]["n"], 0)
    edges = np.linspace(-1, 1, 51)
    h, _ = np.histogram(x, edges)
    a = d["all"]["alphaG"][0]
    pdf = lambda t: (1. - a * ALPHA_L * t) / 2.  # noqa: E731
    mu = n * binned(pdf, edges)
    x2, nb = chi2(h, mu, np.sqrt(h))
    fig, [(ax, axp)] = with_pulls()
    title = {"physics": r"$\Lambda_b\to\Lambda\gamma$ HELAMP (EvtGen)", "phsp": r"$\Lambda_b\to\Lambda\gamma$ PHSP (EvtGen)"}[sample]
    ts.points(ax, edges, h, label=f"generated decays ({n:,})")
    xs = np.linspace(-1, 1, 200)
    ax.plot(xs, n * 0.04 * pdf(xs), color=COLORS["fit"], label=r"fit: $1-\alpha_\gamma\,\alpha_\Lambda\cos\theta_p$, flat acceptance")
    ax.set(ylabel="Decays / 0.04", xlim=(-1, 1), ylim=(0, (2.1 if sample == "physics" else 2.6) * h.max()))
    sci(ax)
    ts.label(ax, sub=title + ", generator level")
    ax.legend(loc="lower left", fontsize=10)
    lines = [rf"all: $\alpha_\gamma$ = {a:+.4f} ± {d['all']['alphaG'][1]:.4f}",
             rf"$\Lambda_b$: {d['Lb']['alphaG'][0]:+.4f} ± {d['Lb']['alphaG'][1]:.4f}",
             rf"$\bar\Lambda_b$: {d['antiLb']['alphaG'][0]:+.4f} ± {d['antiLb']['alphaG'][1]:.4f}",
             rf"$\chi^2$/ndf = {x2:.0f}/{nb - 1}"]
    if sample == "physics":
        lines.insert(1, "expected 0.642/0.754 = 0.852")
    infobox(ax, lines, fontsize=10, y=0.79)
    pull_panel(axp, edges, h, mu, r"generated $\cos\theta_p$")
    ts.save(fig, f"closure_generator_{sample}.png")


def fig_generator_vs_reco():
    d = json.loads((GEN / "generator_level_closure.json").read_text())
    g = d["generator_level"]["physics"]; ref = g["all"]["alphaG"]
    rows = [(r"generator, $\Lambda_b+\bar\Lambda_b$", g["all"]["alphaG"], "black", "o"),
            (r"generator, $\Lambda_b$", g["Lb"]["alphaG"], "0.45", "o"),
            (r"generator, $\bar\Lambda_b$", g["antiLb"]["alphaG"], "0.45", "o")]
    for scen, r in d["reconstruction_level"].items():
        rows.append((f"reco: {SCEN_NAMES.get(scen, scen)}", r["alphaG"], COLORS["signal"] if scen == SCEN else COLORS["zbb"], "s"))
    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    y = np.arange(len(rows))[::-1]
    ax.axvspan(ref[0] - ref[1], ref[0] + ref[1], color="0.85", label=r"generator level (all) $\pm1\sigma$")
    ax.axvline(d["expected_abs_physics"], color="black", ls="--", lw=1.2, label=f"0.642/0.754 = {d['expected_abs_physics']:.3f}")
    for (lab, v, col, mk), yy in zip(rows, y):
        ax.errorbar([v[0]], [yy], xerr=[v[1]], fmt=mk, color=col, ms=6, capsize=3, lw=1.5)
    ax.axhline(y[2] - 0.5, color="0.6", lw=0.8)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=10)
    ax.set_xlabel(r"fitted $\alpha_\gamma$ (PDF with $\alpha_\Lambda$ = 0.754)")
    ax.set_xlim(0.83, 0.875); ax.set_ylim(-0.8, len(rows) + 0.9)
    ax.tick_params(axis="y", which="minor", left=False, right=False)
    ts.label(ax, sub="HELAMP: generator (flat acc.) vs reco (PHSP acc.)")
    ax.legend(loc="upper center", fontsize=10.5, ncol=2, bbox_to_anchor=(0.35, -0.13))
    ts.save(fig, "closure_generator_vs_reco.png")


# ---------------------------------------------------------------- gallery (backup figures)
SH_DSCB = SH / "out_score0p99684_dscb_bkgangle0p9"
T082 = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007")
T1 = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007")
TFD = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_feeddown_20261007/lambda3_arm_narrow")
SCENARIOS = ("baseline", "lambda3", "lambda3_arm_narrow", "lambda3_arm_broad", "lambda3_arm_narrow_pi0", "lambda3_arm_narrow_pi0eta")
TOY_SETS = [  # (directory, short name, description)
    (T082 / "dscb_lambda3_arm_narrow", "a082_A", r"DSCB, $\alpha_\gamma^{\rm gen}=0.82$, fit A ($\alpha_\gamma$, $f_{\rm sig}$, $k$ free)"),
    (T082 / "dscb_lambda3_arm_narrow_floatshapes", "a082_B", r"DSCB, $\alpha_\gamma^{\rm gen}=0.82$, fit B (+ comb. angle, signal $\mu,\sigma$)"),
    (T082 / "dscb_lambda3_arm_narrow_alphagen0p0", "agen0p0", r"DSCB, $\alpha_\gamma^{\rm gen}=0$, fit A"),
    (T082 / "dscb_lambda3_arm_narrow_alphagen0p5", "agen0p5", r"DSCB, $\alpha_\gamma^{\rm gen}=0.5$, fit A"),
    (T082 / "dscb_lambda3_arm_narrow_alphagen1p0", "agen1p0", r"DSCB, $\alpha_\gamma^{\rm gen}=1$, fit A"),
    (T082 / "lambda3_arm_narrow_nscale0p25", "nscale0p25", r"DSCB, $\alpha_\gamma^{\rm gen}=0.82$, $n_{\rm data}\times1/4$"),
    (T082 / "lambda3_arm_narrow_nscale0p5", "nscale0p5", r"DSCB, $\alpha_\gamma^{\rm gen}=0.82$, $n_{\rm data}\times1/2$"),
    (T082 / "lambda3_arm_narrow_nscale1p5", "nscale1p5", r"DSCB, $\alpha_\gamma^{\rm gen}=0.82$, $n_{\rm data}\times1.5$"),
    (T082 / "lambda3_arm_narrow_nscale2", "nscale2", r"DSCB, $\alpha_\gamma^{\rm gen}=0.82$, $n_{\rm data}\times2$"),
] + [(T1 / f"gaussian_{s}", f"gauss_{s}", rf"Gaussian, $\alpha_\gamma^{{\rm gen}}=1$, {SCEN_NAMES[s]}") for s in SCENARIOS] + [
    (T1 / "gaussian_lambda3_arm_narrow_accflat", "gauss_accflat", r"Gaussian, $\alpha_\gamma^{\rm gen}=1$, baseline yields, flat acceptance"),
    (T1 / "gaussian_lambda3_arm_narrow_acclambda3", "gauss_acclambda3", r"Gaussian, $\alpha_\gamma^{\rm gen}=1$, baseline yields, $\lambda3$ acceptance"),
    (T1 / "dscb_lambda3_arm_narrow", "dscb_a1", r"DSCB, $\alpha_\gamma^{\rm gen}=1$, fit A"),
]
FD_CFG = {"ref": (r"no $\Lambda\eta$ / fit S+B", "black"),
          "eta_ignored": (r"with $\Lambda\eta$ / fit S+B", COLORS["lambda_eta"]),
          "eta_free": (r"with $\Lambda\eta$ / fit $\Lambda\eta$, $f_\eta$ free", COLORS["signal"]),
          "eta_fixed": (r"with $\Lambda\eta$ / fit $\Lambda\eta$, $f_\eta$ fixed", COLORS["zbb"]),
          "eta_template": (r"2D-MC $\Lambda\eta$ / fit parametric, $f_\eta$ free", COLORS["zss"])}
GAL_SHORT = {"baseline": r"$\pm12.5$ MeV $\Lambda$", "lambda3": r"$\pm3$ MeV $\Lambda$", "lambda3_arm_narrow": "narrow Arm. (baseline)",
             "lambda3_arm_broad": "broad Arm. veto", "lambda3_arm_narrow_pi0": r"+ $\pi^0$ veto", "lambda3_arm_narrow_pi0eta": r"+ $\pi^0$, $\eta$ vetoes"}
GALLERY = []


def gal(file, title, caption):
    GALLERY.append({"file": file, "title": title, "caption": caption})


def gal_acceptance_closure():
    summ = json.loads((SH_DSCB / "fit_inputs_summary.json").read_text())
    for s in SCENARIOS:
        fi = summ[s]; name = GAL_SHORT[s]
        fig_acceptance_fit(fi, s, f"gal_toy_acc_{s}.png", name)
        gal(f"gal_toy_acc_{s}.png", f"PHSP acceptance: {s}",
            f"Legendre-4 acceptance fit to selected PHSP reconstructed cos θp ({fi['acceptance']['n_candidates']:,} candidates), scenario {s}.")
        fig_closure(fi, s, f"gal_toy_closure_{s}.png", name)
        cl = fi["closure_helamp"]["alphaG"]
        gal(f"gal_toy_closure_{s}.png", f"HELAMP closure: {s}",
            f"HELAMP signal fitted with that acceptance: αγ = {cl[0]:.4f} ± {cl[1]:.4f} (expected 0.852), scenario {s}.")


def _toy_tree(d):
    import uproot
    return uproot.open(d / "toys_merged.root")["treeToys"].arrays(library="np"), json.loads((d / "toy_summary.json").read_text())


def gal_toy_sets():
    edges = np.linspace(-4, 4, 17); xs = np.linspace(-4, 4, 300)
    for d, short, desc in TOY_SETS:
        if not (d / "toy_summary.json").is_file():
            print(f"  missing {d}"); continue
        t, s = _toy_tree(d)
        a, fsg = s["alphaG"], s["fSig"]; n = len(t["alphaG_Fit"])
        check(f"{short} alphaG sigma", t["alphaG_Err"].mean(), a["mean_error"], 1e-6)
        check(f"{short} alphaG pull width", t["alphaG_Pull"].std(ddof=1), a["pull_width"], 1e-6)
        fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
        for ax, v, lab, st, col in ((axes[0], "alphaG", r"$\alpha_\gamma$", a, COLORS["signal"]),
                                    (axes[1], "fSig", r"$f_{\rm sig}$", fsg, COLORS["zbb"])):
            ax.hist(t[f"{v}_Fit"], 12, histtype="stepfilled", color=col, alpha=0.35, ec=col, lw=1.5,
                    label=f"{n} toys: mean {st['mean_fit']:.4f}, RMS {st['rms_fit']:.4f}")
            ax.axvline(st["generated"], color="black", ls="--", lw=1.4, label=f"generated {st['generated']:.4g}")
            ax.set(xlabel=f"fitted {lab}", ylabel="Toys / bin"); ts.headroom(ax, 1.9)
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
            ts.label(ax, sub=rf"mean error {st['mean_error']:.4f}")
            ax.legend(loc="upper left", fontsize=9.5, bbox_to_anchor=(0.0, 0.84))
        ax = axes[2]
        for v, col, lab in (("alphaG", COLORS["signal"], r"$\alpha_\gamma$"), ("fSig", COLORS["zbb"], r"$f_{\rm sig}$"),
                            ("CombSlopenCombBkg", COLORS["zss"], r"slope $k$")):
            p = t[f"{v}_Pull"]
            ax.hist(p, edges, histtype="step", color=col, lw=1.8,
                    label=rf"{lab}: {p.mean():+.2f}, width {p.std(ddof=1):.2f}")
        ax.plot(xs, n * 0.5 * np.exp(-xs**2 / 2) / np.sqrt(2 * np.pi), color="black", ls=":", lw=1.4, label=r"$\mathcal{N}(0,1)$")
        ax.set(xlabel="Pull = (fit − generated)/error", ylabel="Toys / 0.5", xlim=(-4, 4)); ts.headroom(ax, 2.0)
        ts.label(ax, sub="pulls: mean, width")
        ax.legend(loc="upper left", fontsize=9.5, bbox_to_anchor=(0.0, 0.84))
        fig.suptitle(desc, fontsize=13, y=1.0)
        fig.tight_layout(w_pad=1.5)
        ts.save(fig, f"gal_toy_set_{short}.png")
        gal(f"gal_toy_set_{short}.png", f"Toys: {short}",
            f"{s['toys']} toys ({s.get('label', short)}): σ(αγ) = {a['mean_error']:.4f}, pull width {a['pull_width']:.2f} ± {a['pull_width_error']:.2f}; slope pulls from the macro tree.")


def gal_sigma_vs_alphagen():
    pts = []
    for d in ("dscb_lambda3_arm_narrow_alphagen0p0", "dscb_lambda3_arm_narrow_alphagen0p5", "dscb_lambda3_arm_narrow",
              "dscb_lambda3_arm_narrow_alphagen1p0"):
        s = json.loads((T082 / d / "toy_summary.json").read_text())["alphaG"]; tt = json.loads((T082 / d / "toy_summary.json").read_text())["toys"]
        pts.append((s["generated"], s["mean_error"], s["rms_fit"], s["rms_fit"] / np.sqrt(2 * (tt - 1)), s["mean_fit"]))
    pts = np.array(pts)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=ts.WIDE)
    ax.plot(pts[:, 0], 1e3 * pts[:, 1], "o-", color=COLORS["signal"], ms=7, label=r"mean fit error $\sigma(\alpha_\gamma)$")
    ax.errorbar(pts[:, 0], 1e3 * pts[:, 2], yerr=1e3 * pts[:, 3], fmt="s", mfc="white", color=COLORS["comb"], ms=6,
                label=r"RMS of fitted $\alpha_\gamma$")
    ax.set(xlabel=r"generated $\alpha_\gamma$", ylabel=r"$\sigma(\alpha_\gamma)$ [$10^{-3}$]", xlim=(-0.1, 1.1), ylim=(3.0, 5.6))
    ts.label(ax, sub=r"64 toys per point, baseline, DSCB, fit A, $N_Z=6\times10^{12}$")
    ax.legend(loc="lower left")
    ax2.errorbar(pts[:, 0], 1e3 * (pts[:, 4] - pts[:, 0]), yerr=1e3 * pts[:, 2] / 8, fmt="o", color="black", ms=6,
                 label=r"$\langle\hat\alpha_\gamma\rangle-\alpha_\gamma^{\rm gen}$ (error RMS$/\sqrt{64}$)")
    ax2.axhline(0, color="0.5", lw=1)
    ax2.set(xlabel=r"generated $\alpha_\gamma$", ylabel=r"bias [$10^{-3}$]", xlim=(-0.1, 1.1), ylim=(-3, 3))
    ts.label(ax2, sub="fit bias vs generated value")
    ax2.legend(loc="lower left")
    ts.save(fig, "gal_toy_sigma_vs_alphagen.png")
    gal("gal_toy_sigma_vs_alphagen.png", "Precision and bias vs generated αγ",
        "σ(αγ) falls from " + f"{pts[0, 1]:.4f} at αγ = 0 to {pts[-1, 1]:.4f} at αγ = 1; no bias at any generated value.")


def _fd_toys():
    out = {}
    for c in FD_CFG:
        rows = [t for ch in json.loads((TFD / f"toys_{c}.json").read_text()) for t in ch["toys"]]
        ch0 = json.loads((TFD / f"toys_{c}.json").read_text())[0]["true"]
        out[c] = ({k: np.array([r[k][0] for r in rows if r["status"] == 0]) for k in ("alphaG", "fSig", "fEta")},
                  {k: np.array([r[k][1] for r in rows if r["status"] == 0]) for k in ("alphaG", "fSig", "fEta")}, ch0)
    return out


def gal_feeddown():
    summ = json.loads((TFD / "feeddown_toy_summary.json").read_text())["configs"]
    fd = _fd_toys()
    for c, (v, e, tr) in fd.items():
        check(f"feeddown {c} alphaG sigma", e["alphaG"].mean(), summ[c]["alphaG"]["mean_error"], 1e-9)
        check(f"feeddown {c} alphaG mean", v["alphaG"].mean(), summ[c]["alphaG"]["mean_fit"], 1e-9)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=ts.WIDE)
    edges = np.linspace(0.755, 0.835, 41)
    for c, (lab, col) in FD_CFG.items():
        a = summ[c]["alphaG"]
        ax.hist(fd[c][0]["alphaG"], edges, histtype="step", lw=1.8, color=col,
                label=rf"{lab}: bias ${a['bias']:+.4f}$")
    ax.axvline(0.82, color="0.4", ls="--", lw=1.2, label=r"generated $\alpha_\gamma=0.82$")
    ax.set(xlabel=r"fitted $\alpha_\gamma$", ylabel="Toys / 0.002"); ts.headroom(ax, 1.8)
    ts.label(ax, sub=r"128 toys per configuration, baseline, $\Lambda\eta$ = $9.1\times10^4$")
    ax.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 0.84))
    pe = np.linspace(-5, 5, 21); xs = np.linspace(-5, 5, 300)
    for c, (lab, col) in FD_CFG.items():
        if c == "eta_ignored":
            continue
        p = (fd[c][0]["alphaG"] - fd[c][2]["alphaG"]) / fd[c][1]["alphaG"]
        a = summ[c]["alphaG"]
        ax2.hist(p, pe, histtype="step", lw=1.8, color=col, label=rf"{lab}: {a['pull_mean']:+.2f} / {a['pull_width']:.2f}")
    ax2.plot(xs, 128 * 0.5 * np.exp(-xs**2 / 2) / np.sqrt(2 * np.pi), "k:", lw=1.4, label=r"$\mathcal{N}(0,1)$")
    pi = summ["eta_ignored"]["alphaG"]["pull_mean"]
    ax2.set(xlabel=r"$\alpha_\gamma$ pull (mean / width)", ylabel="Toys / 0.5", xlim=(-5, 5)); ts.headroom(ax2, 1.9)
    ts.label(ax2, sub=rf"$\Lambda\eta$ ignored: pull mean {pi:+.1f} (off scale)")
    ax2.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 0.84))
    ts.save(fig, "gal_toy_feeddown_alpha.png")
    gal("gal_toy_feeddown_alpha.png", "Λη feed-down toys: fitted αγ and pulls",
        f"Ignoring Λη shifts αγ by {summ['eta_ignored']['alphaG']['bias']:+.4f}; with the Λη component (free, fixed, or generated from the 2D MC histogram) the pulls are unbiased.")
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=ts.WIDE)
    true = fd["eta_free"][2]["fEta"]
    edges = np.linspace(true - 0.006, true + 0.006, 31)
    for c in ("eta_free", "eta_template"):
        lab, col = FD_CFG[c]; st = summ[c]["fEta"]
        ax.hist(fd[c][0]["fEta"], edges, histtype="step", lw=1.8, color=col,
                label=rf"{lab}: mean {st['mean_fit']:.5f}, $\sigma$ {st['mean_error']:.5f}")
    ax.axvline(true, color="black", ls="--", lw=1.3, label=rf"true $f_\eta$ = {true:.5f}")
    ax.set(xlabel=r"fitted $f_\eta$", ylabel="Toys / bin"); ts.headroom(ax, 1.8)
    ts.label(ax, sub=r"$\Lambda\eta$ fraction of $n_{\rm data}$")
    ax.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 0.84))
    for c in ("eta_free", "eta_template"):
        lab, col = FD_CFG[c]
        ax2.scatter(fd[c][0]["fEta"] - true, fd[c][0]["alphaG"] - 0.82, s=10, color=col, alpha=0.7, label=lab)
    ax2.axhline(0, color="0.5", lw=0.8); ax2.axvline(0, color="0.5", lw=0.8)
    r = np.corrcoef(fd["eta_free"][0]["fEta"], fd["eta_free"][0]["alphaG"])[0, 1]
    ax2.set(xlabel=r"$\hat f_\eta - f_\eta^{\rm true}$", ylabel=r"$\hat\alpha_\gamma - 0.82$")
    ax2.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5)); ts.headroom(ax2, 1.6)
    ts.label(ax2, sub=rf"correlation ($f_\eta$ free): {r:+.2f}")
    ax2.legend(loc="lower left", fontsize=9)
    ts.save(fig, "gal_toy_feeddown_feta.png")
    gal("gal_toy_feeddown_feta.png", "Λη feed-down toys: fitted Λη fraction",
        f"f_η is recovered without bias (pull {summ['eta_free']['fEta']['pull_mean']:+.2f} / {summ['eta_free']['fEta']['pull_width']:.2f}); its fitted-value correlation with αγ is {r:+.2f}.")


def gal_sigma_by_scenario():
    rows = []
    for d, short, desc in TOY_SETS:
        f = d / "toy_summary.json"
        if f.is_file() and short.startswith(("gauss", "dscb_a1", "a082")):
            a = json.loads(f.read_text())["alphaG"]
            rows.append((short, desc, a["mean_error"], a["rms_fit"], a["generated"]))
    fig, ax = plt.subplots(figsize=(12, 6.0))
    y = np.arange(len(rows))[::-1]
    for yy, (short, desc, se, rms, gen) in zip(y, rows):
        col = COLORS["signal"] if short.startswith("a082") else (COLORS["zbb"] if short.startswith("gauss") else COLORS["zss"])
        ax.plot(1e3 * se, yy, "o", color=col, ms=7)
        ax.plot(1e3 * rms, yy, "s", mfc="white", color=col, ms=6)
        ax.text(1e3 * max(se, rms) + 0.08, yy, f"{se:.4f} ({100 * se / gen:.2f}%)", va="center", fontsize=9.5)
    ax.set_yticks(y, [r[1] for r in rows], fontsize=9.5)
    ax.plot([], [], "o", color="0.3", ms=7, label=r"mean fit error"); ax.plot([], [], "s", mfc="white", color="0.3", ms=6, label="RMS of fits")
    ax.set(xlabel=r"$\sigma(\alpha_\gamma)$ [$10^{-3}$]", xlim=(3.4, 7.5), ylim=(-0.7, len(rows) + 1.6))
    ax.legend(loc="lower right")
    ts.label(ax, sub=r"64 toys per line, $N_Z=6\times10^{12}$" + "\n" + r"red: DSCB $\alpha_\gamma=0.82$, blue: Gaussian $\alpha_\gamma=1$, orange: DSCB $\alpha_\gamma=1$")
    ts.save(fig, "gal_toy_sigma_by_scenario.png")
    gal("gal_toy_sigma_by_scenario.png", "σ(αγ) for every toy configuration",
        "Mean fit error (filled) and RMS of fitted values (open) for the selection scenarios (Gaussian, αγ = 1), the acceptance variants and the DSCB configurations.")


def gallery():
    gal_toy_sets(); gal_sigma_by_scenario(); gal_sigma_vs_alphagen(); gal_feeddown(); gal_acceptance_closure()
    (ts.FIGDIR / "gallery_toys.json").write_text(json.dumps(GALLERY, indent=1, ensure_ascii=False) + "\n")
    print(f"gallery: {len(GALLERY)} figures -> {ts.FIGDIR / 'gallery_toys.json'}")


FIGS = {
    "toy_acceptance_by_stage": fig_acceptance_by_stage,
    "toy_alpha_vs_costhetap": fig_alpha_vs_costhetap,
    "toy_acceptance_fit": fig_acceptance_fit,
    "toy_closure": fig_closure,
    "toy_signal_mass_dscb": fig_signal_mass,
    "toy_bkg_vs_score": fig_bkg_vs_score,
    "toy_bkg_angle_by_region": fig_bkg_angle_by_region,
    "toy_poly4_vs_background": fig_poly4_vs_background,
    "toy_fit_example": fig_toy_fit_example,
    "toy_pulls": fig_toy_pulls,
    "toy_vs_expectation": fig_toy_vs_expectation,
    "closure_generator_physics": lambda: fig_generator("physics"),
    "closure_generator_phsp": lambda: fig_generator("phsp"),
    "closure_generator_vs_reco": fig_generator_vs_reco,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="+", choices=sorted(FIGS), help="figures to make (default: all)")
    ap.add_argument("--gallery", action="store_true", help="make only the backup gallery (gal_toy_*.png + gallery_toys.json)")
    args = ap.parse_args()
    t0 = time.time()
    if args.gallery:
        gallery()
    for name in ([] if args.gallery else (args.only or FIGS)):
        t = time.time()
        print(f"[{name}]", flush=True)
        FIGS[name]()
        print(f"  -> {ts.FIGDIR / (name + '.png')} ({time.time() - t:.1f} s)", flush=True)
    bad = [c for c in CHECKS if not c[3]]
    print(f"{len(CHECKS)} cross-checks, {len(bad)} mismatches; total {time.time() - t0:.0f} s")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
