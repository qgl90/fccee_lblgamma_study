#!/usr/bin/env python3
"""Expected branching-fraction limit reach per calorimeter design for twin B0/Bs radiative modes.

For each pair (gamma gamma; K*0 gamma when its samples exist) and design, a binned
model in the B mass region is built from the design's own shapes (Stage-1 outputs of
the forced samples, truth-matched for signals):

  n_i = N_rare R_i + N_twin T_i + N_peak P_i + N_flat / n_bins

  N_rare  rare mode (B0 -> gamma gamma; Bs -> anti-K*0 gamma), tested at zero
  N_twin  the other mode at its measured or assumed rate (free in the fit)
  N_peak  peaking fakes at their PDG rate, shape from the forced sample (fixed):
          B0 -> pi0 pi0 with merged pi0 for gamma gamma
  N_flat  combinatorial, flat, scanned (not measured yet: the Zbb reprocessing per
          design is the next step), free in the fit

N = N_Z B(Z->bb) 2 f_q B x efficiency; efficiency = generated decays with >= 1 truth-matched
candidate in the mass region (design-dependent). Signal shapes are unbinned double-sided
Crystal Ball fits per design, so the tail of a large twin peak under the rare one is
extrapolated smoothly beyond the sample statistics (with ~1e5 events the tail of a 1e7-event
twin is otherwise unconstrained); the peaking-fake shape is a Gaussian KDE. The expected (median, background-only)
95% CL upper limit uses the asymptotic CLs result N_UL = 1.96 sigma(N_rare), with
sigma from the Asimov Fisher information profiled over N_twin and N_flat, floored at
3.0 events (zero-background Poisson limit). This is a counting-shape projection: no
systematic uncertainties, flat background, perfect knowledge of the shapes.
"""
import argparse
import json
from pathlib import Path
import sys

import awkward as ak
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import signal_designs as sd  # noqa: E402
import talk_style as ts  # noqa: E402  (path set by signal_designs)
import matplotlib.pyplot as plt  # noqa: E402

REF = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
NB0 = REF["N_Z"] * REF["B_Zbb"] * REF["two_b_hadrons"] * REF["f_d"]["value"]
NBS = REF["N_Z"] * REF["B_Zbb"] * REF["two_b_hadrons"] * REF["f_s"]["value"]
FLAT = [0.1, 1., 10., 100., 1e3, 1e4]  # combinatorial events per 100 MeV
EVENTS_PER_FILE = 1000


def sample(study, fallback, name, prefix):
    paths = sd.files(study, name) or sd.files(fallback, name)
    if not paths:
        return None
    a = sd.read(paths, [f"{prefix}_mass", f"{prefix}_truth_matched"] + [f"{prefix}_mass_calo_{d}" for d in sd.DESIGNS])
    return {"arr": a, "generated": EVENTS_PER_FILE * len(paths), "study": study if sd.files(study, name) else fallback}


def masses(s, prefix, design, truth):
    a = s["arr"]
    m = a[f"{prefix}_mass" if design == "nominal" else f"{prefix}_mass_calo_{design}"]
    if truth:
        m = m[a[f"{prefix}_truth_matched"] == 1]
    return ak.to_numpy(ak.flatten(m))


def event_efficiency(s, prefix, design, lo, hi):
    """Generated decays with >= 1 truth-matched candidate in [lo, hi] (one per event, not per candidate)."""
    a = s["arr"]
    m = a[f"{prefix}_mass" if design == "nominal" else f"{prefix}_mass_calo_{design}"]
    ok = (a[f"{prefix}_truth_matched"] == 1) & (m > lo) & (m < hi)
    return float(ak.sum(ak.any(ok, axis=1))) / s["generated"]


def dscb_pdf(x, mu, sig, al, nl, ar, nr):
    t = (x - mu) / sig
    out = np.exp(-0.5 * t * t)
    lo, hi = t < -al, t > ar
    out[lo] = np.exp(nl * np.log(nl / al) - 0.5 * al * al - nl * np.log(nl / al - al - t[lo]))
    out[hi] = np.exp(nr * np.log(nr / ar) - 0.5 * ar * ar - nr * np.log(nr / ar - ar + t[hi]))
    return out


def dscb_template(m, edges):
    """Unbinned DSCB fit in the mass region; returns bin probabilities from the fitted shape,
    so tails far below the sample statistics are extrapolated smoothly."""
    from scipy.optimize import minimize
    lo, hi = edges[0], edges[-1]
    m = m[(m > lo) & (m < hi)]
    grid = np.linspace(lo, hi, 4001)
    med = np.median(m); w = np.subtract(*np.percentile(m, [75, 25])) / 1.35
    def nll(p):
        mu, ls, la, lnl, ra, lnr = p
        par = (mu, np.exp(ls), np.exp(la), 1. + np.exp(lnl), np.exp(ra), 1. + np.exp(lnr))
        norm = np.trapezoid(dscb_pdf(grid, *par), grid)
        v = dscb_pdf(m, *par) / norm
        return -np.sum(np.log(np.maximum(v, 1e-300)))
    x0 = [med, np.log(w), np.log(1.5), np.log(2.), np.log(1.5), np.log(2.)]
    r = minimize(nll, x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-5, "fatol": 1e-4})
    mu, ls, la, lnl, ra, lnr = r.x
    par = (mu, np.exp(ls), np.exp(la), 1. + np.exp(lnl), np.exp(ra), 1. + np.exp(lnr))
    cdf = np.concatenate([[0.], np.cumsum(0.5 * (dscb_pdf(grid[1:], *par) + dscb_pdf(grid[:-1], *par)) * np.diff(grid))])
    cdf /= cdf[-1]
    probs = np.diff(np.interp(edges, grid, cdf))
    return probs, {"mu": par[0], "sigma": par[1], "alpha_l": par[2], "n_l": par[3], "alpha_r": par[4], "n_r": par[5],
                   "n_fit": int(len(m)), "converged": bool(r.success)}


def smooth_template(m, edges):
    """Peaking-fake shape: Gaussian KDE (Scott bandwidth) integrated per bin."""
    from scipy.stats import gaussian_kde
    m = m[(m > edges[0] - 0.3) & (m < edges[-1] + 0.3)]
    if len(m) < 5:
        h, _ = np.histogram(m, edges); return h / max(h.sum(), 1)
    grid = np.linspace(edges[0], edges[-1], 2001)
    pdf = gaussian_kde(m)(grid)
    cdf = np.concatenate([[0.], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(grid))])
    probs = np.diff(np.interp(edges, grid, cdf))
    return probs / probs.sum()


def template(m, edges):
    h, _ = np.histogram(m, edges)
    return h.astype(float), float(h.sum())


def expected_ul(R, T, P, n_twin, n_peak, n_flat, nb):
    """sigma(N_rare) at N_rare = 0 from the Asimov Fisher matrix over (N_rare, N_twin, N_flat)."""
    flat = np.full(nb, 1. / nb)
    n = n_twin * T + n_peak * P + n_flat * flat
    n = np.maximum(n, 1e-9)
    J = np.vstack([R, T, flat])          # d n_i / d theta
    I = (J / n) @ J.T
    try:
        cov = np.linalg.inv(I)
    except np.linalg.LinAlgError:
        return np.inf, np.inf
    s_rare = np.sqrt(cov[0, 0]); s_twin = np.sqrt(cov[1, 1])
    return max(1.96 * s_rare, 3.0), s_twin


def run_pair(cfg, designs):
    rare = sample(cfg["study"], cfg["fallback"], cfg["rare"], cfg["prefix"])
    twin = sample(cfg["study"], cfg["fallback"], cfg["twin"], cfg["prefix"])
    peak = sample(cfg["study"], cfg["fallback"], cfg["peak"], cfg["prefix"]) if cfg.get("peak") else None
    if rare is None or twin is None:
        return None
    edges = np.arange(cfg["range"][0], cfg["range"][1] + 1e-9, 0.02); nb = len(edges) - 1
    width_100 = (cfg["range"][1] - cfg["range"][0]) / 0.1
    out = {"range_gev": cfg["range"], "rare": cfg["rare"], "twin": cfg["twin"], "peak": cfg.get("peak"),
           "generated": {"rare": rare["generated"], "twin": twin["generated"], "peak": peak["generated"] if peak else 0},
           "studies": {"rare": rare["study"], "twin": twin["study"], "peak": peak["study"] if peak else None},
           "n_produced_per_unit_bf": {"rare": cfg["n_rare"], "twin": cfg["n_twin"]}, "designs": {}}
    for d in designs:
        lo, hi = cfg["range"]
        R, fit_r = dscb_template(masses(rare, cfg["prefix"], d, True), edges)
        T, fit_t = dscb_template(masses(twin, cfg["prefix"], d, True), edges)
        eps_r = event_efficiency(rare, cfg["prefix"], d, lo, hi)
        eps_t = event_efficiency(twin, cfg["prefix"], d, lo, hi)
        if peak:
            Pm = masses(peak, cfg["prefix"], d, False)
            npk = float(np.sum((Pm > lo) & (Pm < hi)))   # fake candidates in the region (all kept)
            P = smooth_template(Pm, edges)
            n_peak = cfg["peak_rate"] * npk / peak["generated"]
        else:
            P, n_peak = np.zeros(nb), 0.
        res = {"eff_rare": eps_r, "eff_twin": eps_t, "n_peak_expected": n_peak, "shape_rare": fit_r, "shape_twin": fit_t,
               "scan": {}}
        for bf_twin in cfg["twin_bf_scan"]:
            n_twin = cfg["n_twin"] * bf_twin * eps_t
            rows = []
            for f in FLAT:
                ul, s_twin = expected_ul(R, T, P, n_twin, n_peak, f * width_100, nb)
                rows.append({"flat_per_100mev": f, "ul_events": ul, "ul_bf": ul / (cfg["n_rare"] * eps_r),
                             "twin_rel_precision": s_twin / n_twin if n_twin > 0 else np.inf, "n_twin": n_twin})
            res["scan"][f"{bf_twin:.3g}"] = rows
        out["designs"][d] = res
    return out


def plot_pair(name, res, cfg, out):
    ref_twin = f"{cfg['twin_bf_ref']:.3g}"
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 4.9))
    for d in ["nominal"] + sd.MAIN:
        r = res["designs"][d]["scan"][ref_twin]
        a1.plot([x["flat_per_100mev"] for x in r], [x["ul_bf"] for x in r], "o-", ms=5, color=sd.COL[d],
                lw=2.2 if d in ("nominal", "best") else 1.5, label=sd.LABEL[d])
        a2.plot([x["flat_per_100mev"] for x in r], [100 * x["twin_rel_precision"] for x in r], "o-", ms=5, color=sd.COL[d],
                lw=2.2 if d in ("nominal", "best") else 1.5)
    if cfg.get("current_limit"):
        a1.axhline(cfg["current_limit"], color="0.3", ls="--", lw=1.2)
        a1.text(9e3, cfg["current_limit"] * 1.25, cfg["current_limit_label"], fontsize=9, color="0.3", ha="right")
    if cfg.get("theory_band"):
        a1.axhspan(*cfg["theory_band"], color="0.85", alpha=0.6, lw=0)
    for ax in (a1, a2):
        ax.set_xscale("log"); ax.set_xlabel("flat combinatorial background [events / 100 MeV]")
    a1.set_yscale("log"); a1.set_ylabel(cfg["ul_label"]); a1.legend(fontsize=8.5, loc="upper left", bbox_to_anchor=(0, 0.86), ncol=2)
    a2.set_ylabel(cfg["twin_label"]); a2.set_yscale("log")
    ts.label(a1, sub=cfg["sub"]); ts.label(a2, sub=cfg["sub2"])
    ys = [x["ul_bf"] for d in ["nominal"] + sd.MAIN for x in res["designs"][d]["scan"][ref_twin]]
    top = max(max(ys), cfg.get("current_limit") or 0, (cfg.get("theory_band") or (0, 0))[1])
    a1.set_ylim(0.5 * min(ys), 600 * top)   # room for the legend above the curves
    ys2 = [100 * x["twin_rel_precision"] for d in ["nominal"] + sd.MAIN for x in res["designs"][d]["scan"][ref_twin]]
    a2.set_ylim(0.8 * min(ys2), 3 * max(ys2))
    fig.tight_layout(); ts.save(fig, f"limit_reach_{name}.png", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", choices=["v1", "v3"], default="v1", help="design table (v1: the 2026-12-05 results)")
    ap.add_argument("--output-dir", type=Path)
    ap.add_argument("--smoke", action="store_true", help="v3 only: the 1k *_smoke validation studies (development)")
    args = ap.parse_args()
    sd.configure(args.table, args.smoke)
    args.output_dir = args.output_dir or REPO / ("presentations/calo_designs_20261205/figures" if args.table == "v1"
                                                 else "presentations/calo_designs_v3_20261206/figures")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    m = REF["modes"]
    pairs = {
        "gammagamma": {"study": sd.STUDY["gg"][0], "fallback": sd.STUDY["gg"][1], "prefix": "gg",
                       "rare": "bd2gammagamma", "twin": "bs2gammagamma", "peak": "bd2pi0pi0",
                       "n_rare": NB0, "n_twin": NBS, "range": (4.9, 5.8),
                       "peak_rate": NB0 * m["B0_pi0pi0"]["value"] * REF["B_pi0_gg"]["value"] ** 2,
                       "twin_bf_scan": m["Bs_gammagamma"]["assumed_scan"], "twin_bf_ref": 3e-7,
                       "current_limit": m["B0_gammagamma"]["limit"], "current_limit_label": r"PDG 2026: $<6.4\times10^{-8}$ (90% CL)",
                       "ul_label": r"expected 95% CL UL on $\mathcal{B}(B^0\to\gamma\gamma)$",
                       "twin_label": r"$\sigma(N_{B_s\to\gamma\gamma})/N$ [%]",
                       "sub": r"$\mathcal{B}(B_s\to\gamma\gamma)=3\times10^{-7}$ (assumed), $B^0\to\pi^0\pi^0$ at PDG",
                       "sub2": r"$B_s\to\gamma\gamma$ yield precision, same fit"},
        "kstgamma": {"study": sd.STUDY["kst"][0], "fallback": sd.STUDY["kst"][1], "prefix": "bk",
                     "rare": "bs2kstgamma", "twin": "bd2kstgamma", "peak": None,
                     "n_rare": NBS * REF["B_Kst0_Kpi"]["value"], "n_twin": NB0 * REF["B_Kst0_Kpi"]["value"], "range": (4.9, 5.8),
                     "twin_bf_scan": [m["B0_Kst0gamma"]["value"]], "twin_bf_ref": m["B0_Kst0gamma"]["value"],
                     "theory_band": (5e-7, 3e-6),
                     "ul_label": r"expected 95% CL UL on $\mathcal{B}(B_s\to\bar K^{*0}\gamma)$",
                     "twin_label": r"$\sigma(N_{B^0\to K^{*0}\gamma})/N$ [%]",
                     "sub": r"$\mathcal{B}(B^0\to K^{*0}\gamma)$ at PDG; band: assumed $B_s$ range",
                     "sub2": r"$B^0\to K^{*0}\gamma$ yield precision, same fit"},
    }
    designs = ["nominal"] + sd.DESIGNS
    summary = {"reference": "config/radiative_bf_reference.json", "flat_scan_per_100mev": FLAT, "pairs": {}}
    for name, cfg in pairs.items():
        res = run_pair(cfg, designs)
        if res is None:
            print(f"{name}: samples missing, skipped"); continue
        summary["pairs"][name] = res
        plot_pair(name, res, cfg, args.output_dir)
        ref = f"{cfg['twin_bf_ref']:.3g}"
        for d in ["nominal"] + sd.MAIN:
            r = {x["flat_per_100mev"]: x for x in res["designs"][d]["scan"][ref]}
            print(f"{name:10s} {d:13s} eff_rare {res['designs'][d]['eff_rare']:.3f} UL(bf) flat=1: {r[1.0]['ul_bf']:.2e}  "
                  f"flat=100: {r[100.0]['ul_bf']:.2e}  flat=1e4: {r[1e4]['ul_bf']:.2e}")
    (args.output_dir.parent / "limit_reach_summary.json").write_text(json.dumps(summary, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
