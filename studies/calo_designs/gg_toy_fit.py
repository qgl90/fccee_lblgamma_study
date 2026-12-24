#!/usr/bin/env python3
"""Toy pseudo-experiments for the frozen B0/Bs -> gamma gamma fit.

The frozen reach (``gg_sm_reach.py``) is an Asimov calculation: the data are
the exact expected counts, so the profile likelihood returns the median
expected significance in the asymptotic limit.  This script adds a separate,
named toy layer:

  * one SM pseudo-data set (Poisson-fluctuated B0 + Bs + Z + pi0pi0) and its
    mass fit;
  * one background-only pseudo-data set (B0 = 0, Bs + Z + pi0pi0) used to
    extract an "observed" 95% CL upper limit on B(B0 -> gamma gamma);
  * an ensemble of background-only toys for the expected limit and its 68%
    band;
  * an ensemble of SM toys for the B0 significance distribution.

The fit is the same 70-bin Poisson likelihood as the frozen result:
B0 and Bs DSCB templates, one measured Z template, and the fixed pi0pi0 KDE.
B0 and Bs yields and the total Z yield float; pi0pi0 is fixed.  The B0 upper
limit uses the frozen profile-likelihood convention q_mu = 1.96^2, with Bs and
Z profiled.  No frozen number is replaced by a toy result.

This is a pseudo-experiment study, not a measurement and not a toy-calibrated
CLs claim.  The B0-absent background-only toy is the dataset from which the
"observed" limit is extracted; the toy ensemble gives the expected median and
68% band.  See the page section for the Asimov explanation.

Usage:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_toy_fit.py \
    --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \
    --out docs/data/gg_toy_fit_20261212.json \
    --figdir studies/calo_designs/figures \
    --toys 500 --seed 20261212
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2 as chi2_dist

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))

import gg_simultaneous_fit as e5  # noqa: E402
import gg_sm_reach as frozen  # noqa: E402

STATUS = "toy_pseudoexperiment_20261212"
Q95 = 1.96 ** 2
DESIGN = "best"
CUT = 0.9999
SCENARIO = "pi0_0p2_eta_1p0"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fit(n, templates, expected, fixed=None, start=None, itmax=80):
    """Poisson fit of three yields with a fixed pi0pi0 component.

    ``templates`` are the B0, Bs and total-Z templates.  The pi0pi0 template is
    added by the caller through ``fixed_pi0`` below.  This function is a
    projected Fisher-scoring fit; it is used only for the toy study.  A yield
    held at zero leaves the Newton step (active set), so the others still reach
    their minimum.
    """
    b0, bs, z = templates
    pp = expected["pi0pi0"] * np.asarray(expected["pi0_template"], float)
    n = np.asarray(n, dtype=float)
    free = [i for i in range(3) if fixed is None or i not in fixed]
    th = np.array([expected["B0"], expected["Bs"], expected["Z"]], float)
    if start is not None:
        th = np.asarray(start, float).copy()
    if fixed:
        for i, value in fixed.items():
            th[i] = float(value)

    def nll(theta):
        mu = theta[0] * b0 + theta[1] * bs + theta[2] * z + pp
        if not np.all(np.isfinite(mu)) or np.any(mu <= 0):
            return math.inf
        return float(np.sum(mu - np.where(n > 0, n * np.log(mu), 0.0)))

    f0 = nll(th)
    for _ in range(itmax):
        mu = th[0] * b0 + th[1] * bs + th[2] * z + pp
        jac = np.vstack([b0, bs, z])
        g = jac @ (1.0 - n / mu)
        active = [i for i in free if not (th[i] <= 0.0 and g[i] >= 0.0)]
        try:
            while active:
                H = (jac[active] / mu) @ jac[active].T
                H.flat[:: len(active) + 1] += 1e-10
                delta = np.linalg.solve(H, -g[active])
                inward = [i for i, d in zip(active, delta) if th[i] > 0.0 or d > 0.0]
                if len(inward) == len(active):
                    break
                active = inward
        except np.linalg.LinAlgError:
            break
        if not active:
            break
        step = 1.0
        accepted = False
        for _ in range(50):
            trial = th.copy()
            trial[active] = np.maximum(0.0, th[active] + step * delta)
            if fixed:
                for i, value in fixed.items():
                    trial[i] = float(value)
            f1 = nll(trial)
            if f1 <= f0 + 1.0e-4 * min(0.0, float(g @ (trial - th))):
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
        moved, th, f0 = float(np.max(np.abs(trial - th))), trial, f1
        if moved < 1.0e-7:
            break
    return th, f0


def covariance(n, templates, theta, pp):
    b0, bs, z = templates
    mu = theta[0] * b0 + theta[1] * bs + theta[2] * z + pp
    jac = np.vstack([b0, bs, z])
    return np.linalg.pinv((jac / mu) @ jac.T)


def profile_limit(n, templates, expected, bf_sm, yield_sm):
    """95% CL upper limit on the B0 yield; Bs and total Z are profiled."""
    theta_hat, nll_hat = fit(n, templates[:3], expected)
    cov = covariance(n, templates, theta_hat, expected["pi0pi0"] * np.asarray(expected["pi0_template"], float))
    sigma = math.sqrt(max(float(cov[0, 0]), 1.0e-12))
    mu_hat = float(theta_hat[0])

    def q(mu):
        theta, nll = fit(n, templates[:3], expected, fixed={0: mu}, start=theta_hat)
        return max(0.0, 2.0 * (nll - nll_hat))

    lo = max(mu_hat, 0.0)
    hi = lo + max(2.0 * sigma, 0.2 * yield_sm)
    for _ in range(40):
        if q(hi) >= Q95:
            break
        hi = lo + 2.0 * (hi - lo)
    else:
        return {
            "converged": False,
            "mu_hat": mu_hat,
            "sigma": sigma,
            "limit_events": None,
            "limit_bf": None,
            "q95": Q95,
        }
    root = brentq(lambda mu: q(mu) - Q95, lo, hi, xtol=1.0e-5, rtol=1.0e-10)
    return {
        "converged": True,
        "mu_hat": mu_hat,
        "sigma": sigma,
        "limit_events": float(root),
        "limit_bf": float(root * bf_sm / yield_sm),
        "q95": Q95,
    }


def significance(n, templates, expected, index):
    theta_hat, nll_hat = fit(n, templates[:3], expected)
    _, nll0 = fit(n, templates[:3], expected, fixed={index: 0.0}, start=theta_hat)
    return math.sqrt(max(0.0, 2.0 * (nll0 - nll_hat)))


def fit_summary(n, templates, expected, bf_sm, yield_sm):
    theta, nll_hat = fit(n, templates[:3], expected)
    b0, bs, z = templates
    pp = expected["pi0pi0"] * np.asarray(expected["pi0_template"], float)
    mu = theta[0] * b0 + theta[1] * bs + theta[2] * z + pp
    cov = covariance(n, templates, theta, pp)
    pulls = (n - mu) / np.sqrt(np.maximum(mu, 1.0))
    pearson = float(np.sum((n - mu) ** 2 / np.maximum(mu, 1.0)))
    dof = len(n) - 3
    out = {
        "yields": {"B0": float(theta[0]), "Bs": float(theta[1]), "Z": float(theta[2]),
                   "pi0pi0": float(expected["pi0pi0"])},
        "yield_uncertainty": {
            "B0": float(math.sqrt(max(cov[0, 0], 0.0))),
            "Bs": float(math.sqrt(max(cov[1, 1], 0.0))),
            "Z": float(math.sqrt(max(cov[2, 2], 0.0))),
        },
        "Z_B0": significance(n, templates, expected, 0),
        "Z_Bs": significance(n, templates, expected, 1),
        "nll": float(nll_hat),
        "pearson_chi2": pearson,
        "dof": dof,
        "chi2_over_dof": pearson / dof,
        "chi2_p_value": float(chi2_dist.sf(pearson, dof)),
        "pull_rms": float(np.sqrt(np.mean(pulls ** 2))),
        "pull_max_abs": float(np.max(np.abs(pulls))),
    }
    out["limit_B0"] = profile_limit(n, templates, expected, bf_sm, yield_sm)
    return out


def draw(rng, expected, comps, b0_yield=None):
    y = np.array([expected["B0"], expected["Bs"], expected["Z"], expected["pi0pi0"]], float)
    if b0_yield is not None:
        y[0] = b0_yield
    return rng.poisson(sum(value * comp for value, comp in zip(y, comps)))


def figure_mass(toy, fit_result, expected, truth, path, title, limit=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    edges = np.asarray(expected["edges"], float)
    x = 0.5 * (edges[1:] + edges[:-1])
    n = np.asarray(toy, float)
    fy = fit_result["yields"]
    b0 = np.asarray(expected["components"][0], float)
    bs = np.asarray(expected["components"][1], float)
    z = np.asarray(expected["components"][2], float)
    pp = expected["pi0pi0"] * np.asarray(expected["pi0_template"], float)
    total = fy["B0"] * b0 + fy["Bs"] * bs + fy["Z"] * z + pp
    bkg = fy["Z"] * z + pp
    sig = fy["B0"] * b0 + fy["Bs"] * bs
    pulls = (n - total) / np.sqrt(np.maximum(total, 1.0))

    fig, axs = plt.subplots(3, 1, figsize=(9.4, 8.2), sharex=True,
                            gridspec_kw={"height_ratios": [2.5, 2.0, 1.2]})
    ax = axs[0]
    ax.errorbar(x, n, yerr=np.sqrt(n), fmt="o", ms=2.8, lw=0.8, color="#222222",
                label="pseudo-data", zorder=3)
    ax.stairs(total, edges, color="#d62728", lw=1.5, label="total fit", zorder=2)
    ax.stairs(bkg, edges, color="#7f7f7f", lw=1.3, ls="--", label="Z + $\\pi^0\\pi^0$", zorder=2)
    ax.stairs(fy["B0"] * b0, edges, color="#257de0", lw=1.0, label="$B^0$ fit", zorder=2)
    ax.stairs(fy["Bs"] * bs, edges, color="#f47230", lw=1.0, label="$B_s$ fit", zorder=2)
    ax.set_yscale("log")
    ax.set_ylabel("events / 20 MeV")
    ax.set_title(title)
    ax.legend(fontsize=7.5, frameon=False, ncol=3, loc="upper right")

    ax = axs[1]
    obs_sub = n - (fy["Z"] * z + pp)
    ax.errorbar(x, obs_sub, yerr=np.sqrt(n), fmt="o", ms=2.8, lw=0.8, color="#222222",
                label="data $-$ Z $-$ $\\pi^0\\pi^0$", zorder=3)
    ax.stairs(sig, edges, color="#d62728", lw=1.5, label="$B^0+B_s$ fit", zorder=2)
    ax.stairs(fy["B0"] * b0, edges, color="#257de0", lw=1.0, label="$B^0$", zorder=2)
    ax.stairs(fy["Bs"] * bs, edges, color="#f47230", lw=1.0, label="$B_s$", zorder=2)
    ax.axhline(0, color="#999999", lw=0.6)
    ax.set_ylabel("background-subtracted")
    ax.legend(fontsize=7.5, frameon=False, ncol=3)

    ax = axs[2]
    ax.axhspan(-2, 2, color="#d9d9d9", alpha=0.6, lw=0)
    ax.axhline(0, color="#666666", lw=0.7)
    ax.plot(x, pulls, "o", ms=2.8, color="#444444")
    ax.set_ylim(-4.5, 4.5)
    ax.set_ylabel("pull / $\\sqrt{\\mu}$")
    ax.set_xlabel("$m_{\\gamma\\gamma}$ [GeV]")
    ax.set_xlim(edges[0], edges[-1])

    note = (f"fitted $B^0$ = {fy['B0']:.0f} $\\pm$ {fit_result['yield_uncertainty']['B0']:.0f}, "
            f"$B_s$ = {fy['Bs']:.0f} $\\pm$ {fit_result['yield_uncertainty']['Bs']:.0f}; "
            f"$Z(B^0)$ = {fit_result['Z_B0']:.2f}, $Z(B_s)$ = {fit_result['Z_Bs']:.2f}")
    if limit and fit_result.get("limit_B0", {}).get("limit_bf") is not None:
        note += f"; observed 95% CL UL = {fit_result['limit_B0']['limit_bf']:.2e}"
    fig.text(0.01, 0.005, note, fontsize=7.5, color="#555555")
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def figure_ensemble(sm, bkg, asimov, observed, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.2))
    ax = axs[0]
    ax.hist(sm["Z_B0"], bins=22, color="#257de0", alpha=0.75, label="SM toys")
    ax.axvline(asimov["Z_B0"], color="#d62728", lw=1.5, ls="--", label=f"Asimov {asimov['Z_B0']:.2f}")
    ax.axvline(observed["Z_B0"], color="#222222", lw=1.2, label=f"selected SM toy {observed['Z_B0']:.2f}")
    ax.set_xlabel("profile $Z(B^0)$")
    ax.set_ylabel("toys")
    ax.legend(fontsize=7, frameon=False)

    ax = axs[1]
    ax.hist(sm["B0_yield"], bins=22, color="#257de0", alpha=0.75, label="SM toys")
    ax.hist(bkg["B0_yield"], bins=22, color="#f2a600", alpha=0.60, label="B-only toys")
    ax.axvline(0, color="#555555", lw=1.0, ls=":")
    ax.axvline(asimov["B0_yield"], color="#d62728", lw=1.5, ls="--", label="SM yield")
    ax.set_xlabel("fitted $B^0$ yield")
    ax.legend(fontsize=7, frameon=False)

    ax = axs[2]
    ax.hist(bkg["limit_bf"], bins=22, color="#f2a600", alpha=0.65, label="B-only toy limits")
    ax.axvspan(bkg["limit_bf_p16"], bkg["limit_bf_p84"], color="#f2a600", alpha=0.12, lw=0, label="toy 68% band")
    ax.axvline(bkg["limit_bf_median"], color="#1f77b4", lw=1.3, ls="-.", label=f"toy median {bkg['limit_bf_median']:.2e}")
    ax.axvline(asimov["limit_bf"], color="#d62728", lw=1.5, ls="--", label=f"Asimov {asimov['limit_bf']:.2e}")
    ax.axvline(observed["limit_bf"], color="#222222", lw=1.2, label=f"pseudo-observed {observed['limit_bf']:.2e}")
    ax.set_xlabel("")
    ax.legend(fontsize=6.5, frameon=False)

    for ax, title in zip(axs, ("SM significance", "Fitted B0 yield", "B0 upper-limit ensemble")):
        ax.set_title(title, fontsize=9)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.subplots_adjust(bottom=0.22)
    fig.text(0.86, 0.018, "95% CL UL on BF", ha="center", va="bottom", fontsize=9)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cands", required=True)
    ap.add_argument("--meta", default=None)
    ap.add_argument("--reference", default=str(REPO / "config/radiative_bf_reference.json"))
    ap.add_argument("--theory", default=str(REPO / "config/gg_b0_bs_theory_20261211.json"))
    ap.add_argument("--veto", default=str(REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json"))
    ap.add_argument("--frozen", default=str(REPO / "docs/data/gg_sm_reach_20261210.json"))
    ap.add_argument("--design", default=DESIGN)
    ap.add_argument("--cut", type=float, default=CUT)
    ap.add_argument("--scenario", default=SCENARIO)
    ap.add_argument("--toys", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--out", required=True)
    ap.add_argument("--figdir", required=True)
    args = ap.parse_args()

    import pandas as pd
    meta_path = Path(args.meta) if args.meta else Path(args.cands + ".meta.json")
    meta = json.loads(meta_path.read_text())
    ref = e5.load_reference(args.reference, args.theory)
    frame = pd.read_parquet(args.cands)
    veto = e5.veto_factors(args.design, args.veto)
    point = e5.reconstruct_point(frame, meta, ref, args.design, args.cut, veto)
    comps = np.array(point.frozen_components(), float)
    yields = np.array(point.yields(args.scenario), float)
    expected = {
        "B0": float(yields[0]), "Bs": float(yields[1]), "Z": float(yields[2]),
        "pi0pi0": float(yields[3]), "components": [c.tolist() for c in comps[:3]],
        "pi0_template": comps[3].tolist(), "edges": point.edges.tolist(),
    }
    bf_sm = frozen.BF["bd2gammagamma"]
    yield_sm = expected["B0"]

    # Asimov closure and the B0-absent expected limit.
    n_asimov = sum(value * comp for value, comp in zip(yields, comps))
    y_b0_absent = yields.copy()
    y_b0_absent[0] = 0.0
    n_b0_absent = sum(value * comp for value, comp in zip(y_b0_absent, comps))
    asimov_fit = fit_summary(n_asimov, comps[:3], expected, bf_sm, yield_sm)
    asimov_ul = profile_limit(n_b0_absent, comps[:3], expected, bf_sm, yield_sm)

    children = np.random.SeedSequence(args.seed).spawn(3)
    rng_sm, rng_bkg, rng_ensemble = (np.random.default_rng(c) for c in children)

    sm_data = draw(rng_sm, expected, comps)
    sm_fit = fit_summary(sm_data, comps[:3], expected, bf_sm, yield_sm)
    bkg_data = draw(rng_bkg, expected, comps, b0_yield=0.0)
    bkg_fit = fit_summary(bkg_data, comps[:3], expected, bf_sm, yield_sm)

    sm_toys = {"B0_yield": [], "Bs_yield": [], "Z_B0": [], "Z_Bs": []}
    for _ in range(args.toys):
        data = draw(rng_ensemble, expected, comps)
        theta, _ = fit(data, comps[:3], expected)
        sm_toys["B0_yield"].append(float(theta[0]))
        sm_toys["Bs_yield"].append(float(theta[1]))
        sm_toys["Z_B0"].append(significance(data, comps[:3], expected, 0))
        sm_toys["Z_Bs"].append(significance(data, comps[:3], expected, 1))

    bkg_toys = {"B0_yield": [], "Z_B0": [], "limit_events": [], "limit_bf": []}
    for _ in range(args.toys):
        data = draw(rng_ensemble, expected, comps, b0_yield=0.0)
        lim = profile_limit(data, comps[:3], expected, bf_sm, yield_sm)
        bkg_toys["B0_yield"].append(float(lim["mu_hat"]))
        bkg_toys["Z_B0"].append(significance(data, comps[:3], expected, 0))
        bkg_toys["limit_events"].append(lim["limit_events"])
        bkg_toys["limit_bf"].append(lim["limit_bf"])

    good_limits = np.array([x for x in bkg_toys["limit_bf"] if x is not None], float)
    summary = {
        "status": STATUS,
        "design": args.design, "cut": args.cut, "scenario": args.scenario,
        "seed": args.seed, "n_toys_per_ensemble": args.toys,
        "asimov": {
            "fit": {k: asimov_fit[k] for k in ("yields", "yield_uncertainty", "Z_B0", "Z_Bs", "chi2_over_dof", "chi2_p_value")},
            "limit_B0_b0_absent": asimov_ul,
            "note": "Asimov: exact expected counts, no Poisson fluctuation; the frozen 5.892/31.60 and 4.49e-9 values are this construction with the frozen fitter.",
        },
        "sm_toy": {"seed_child": 0, "data": sm_data.tolist(), "fit": sm_fit},
        "background_only_toy": {"seed_child": 1, "data": bkg_data.tolist(), "fit": bkg_fit},
        "sm_toys": {
            "n": len(sm_toys["Z_B0"]),
            "Z_B0_median": float(np.median(sm_toys["Z_B0"])),
            "Z_B0_p16": float(np.percentile(sm_toys["Z_B0"], 16)),
            "Z_B0_p84": float(np.percentile(sm_toys["Z_B0"], 84)),
            "B0_yield_median": float(np.median(sm_toys["B0_yield"])),
            "B0_yield_p16": float(np.percentile(sm_toys["B0_yield"], 16)),
            "B0_yield_p84": float(np.percentile(sm_toys["B0_yield"], 84)),
            "Z_Bs_median": float(np.median(sm_toys["Z_Bs"])),
            "Z_B0_values": sm_toys["Z_B0"],
        },
        "background_only_toys": {
            "n": len(bkg_toys["limit_bf"]),
            "n_good_limits": int(len(good_limits)),
            "limit_bf_median": float(np.median(good_limits)),
            "limit_bf_p16": float(np.percentile(good_limits, 16)),
            "limit_bf_p84": float(np.percentile(good_limits, 84)),
            "B0_yield_median": float(np.median(bkg_toys["B0_yield"])),
            "limit_bf_values": bkg_toys["limit_bf"],
        },
        "observed": {
            "sm_Z_B0": sm_fit["Z_B0"],
            "sm_Z_Bs": sm_fit["Z_Bs"],
            "sm_B0_yield": sm_fit["yields"]["B0"],
            "sm_B0_uncertainty": sm_fit["yield_uncertainty"]["B0"],
            "bkg_limit_bf": bkg_fit["limit_B0"]["limit_bf"],
            "bkg_limit_events": bkg_fit["limit_B0"]["limit_events"],
        },
        "conventions": {
            "likelihood": "Poisson, 70 bins of 20 MeV in 4.6-6.0 GeV; B0, Bs and total Z free; pi0pi0 fixed.",
            "significance": "sqrt(2 Delta NLL) with the other signal and Z profiled; q0-like, not a p-value.",
            "limit": "profile-likelihood 95% CL upper limit from q_mu = 1.96^2, Bs and total Z profiled; same convention as frozen reach.",
            "expected": "median of background-only toy limits; p16-p84 is the toy 68% band.",
            "observed": "limit from the fixed background-only toy; no collision data are used.",
            "asimov": "exact expected counts, no Poisson fluctuation; median asymptotic expectation, not an observation.",
            "not_claimed": "not a toy-calibrated CLs, not a measurement, not a replacement of the frozen 2026-12-10 result.",
        },
        "inputs": {
            "cands": args.cands, "cands_sha256": sha256(args.cands),
            "meta": str(meta_path), "reference": args.reference, "theory": args.theory,
            "veto": args.veto, "frozen": args.frozen,
        },
    }

    figdir = Path(args.figdir)
    figure_mass(sm_data, sm_fit, expected, expected, figdir / "gg_toy_sm_fit_20261212.png",
                "SM pseudo-experiment: B$^0$ + B$_s$ fit")
    figure_mass(bkg_data, bkg_fit, expected, expected, figdir / "gg_toy_limit_fit_20261212.png",
                "Background-only pseudo-experiment: observed B$^0$ limit", limit=True)
    figure_ensemble({"Z_B0": sm_toys["Z_B0"], "B0_yield": sm_toys["B0_yield"]},
                    {"B0_yield": bkg_toys["B0_yield"], "limit_bf": good_limits,
                     "limit_bf_median": float(np.median(good_limits)),
                     "limit_bf_p16": float(np.percentile(good_limits, 16)),
                     "limit_bf_p84": float(np.percentile(good_limits, 84))},
                    {"Z_B0": asimov_fit["Z_B0"], "B0_yield": yields[0], "limit_bf": asimov_ul["limit_bf"]},
                    {"Z_B0": sm_fit["Z_B0"], "limit_bf": bkg_fit["limit_B0"]["limit_bf"]},
                    figdir / "gg_toy_ensemble_20261212.png")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: summary[k] for k in ("status", "asimov", "observed")}, indent=1))


if __name__ == "__main__":
    main()
