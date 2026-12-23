#!/usr/bin/env python3
"""An unweighted simultaneous Bd/Bs fit of the archived central Kπγ selection.

This fit never uses the central production rate as a constraint. The MC-identified
phi pilot supplies an alternative-hypothesis shape, not a physical yield prior.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import awkward as ak
from iminuit import Minuit
import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy
from scipy.stats import gaussian_kde
import uproot

from kstar_bd_rate_audit import ARCHIVE, REPO, winners

PILOT = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bkstgamma_bkg_pilot/stage1/bs2phigamma/chunk_0.root")
BD_MASS, BS_MASS, KSTAR_MASS = 5.27966, 5.36693, 0.89555
NAMES = ("bd", "bs", "smooth", "phi", "mass_shift", "width", "alpha_low", "power_low",
         "alpha_high", "power_high", "slope", "curvature")


def dscb(x, mean, width, alpha_low, power_low, alpha_high, power_high):
    """Unnormalized double-sided Crystal Ball, continuous at both joins."""
    t = (x - mean) / width
    y = np.exp(-0.5 * t * t)
    for z, alpha, power in ((-t, alpha_low, power_low), (t, alpha_high, power_high)):
        tail = z > alpha
        y[tail] = np.exp(-0.5 * alpha**2 - power * np.log1p(alpha / power * (z[tail] - alpha)))
    return y


def phi_shape(path, edges):
    """Shape-only pilot; real ϕγ under the Kπ mass hypothesis and no PID cut."""
    with uproot.open(path) as f:
        t = f["events"]
        a = t.arrays(["bk_mass", "bk_kst_mass", "bk_kaon_index", "bk_pion_index", "bk_photon_index",
                      "reco_mc_pdg", "reco_mc_parent_pdg", "reco_mc_parent_index"], entry_stop=1000)
    k, p, g = a.bk_kaon_index, a.bk_pion_index, a.bk_photon_index
    pdg, pp, pi = a.reco_mc_pdg, a.reco_mc_parent_pdg, a.reco_mc_parent_index
    in_range = (a.bk_mass > edges[0]) & (a.bk_mass < edges[-1])
    # Rank before labelling: nearest K* mass among candidates in the fit window.
    slot = ak.argmin(ak.where(in_range, abs(a.bk_kst_mass - KSTAR_MASS), np.inf), axis=1, keepdims=True)
    phi_match = ((abs(pdg[k]) == 321) & (pdg[k] == -pdg[p]) & (pp[k] == 333) & (pi[k] == pi[p])
                 & (pdg[g] == 22) & (abs(pp[g]) == 531))
    chosen = ak.local_index(a.bk_mass) == ak.firsts(slot)[:, None]
    masses = ak.to_numpy(ak.flatten(a.bk_mass[in_range & phi_match & chosen], axis=None))
    kde = gaussian_kde(masses)
    bins = np.array([kde.integrate_box_1d(lo, hi) for lo, hi in zip(edges[:-1], edges[1:])])
    return bins / bins.sum(), len(masses), float(np.sqrt(kde.covariance[0, 0]))


class Spectrum:
    def __init__(self, edges, phi):
        self.edges = edges
        self.phi = phi
        roots, self.weights = np.polynomial.legendre.leggauss(8)
        half = np.diff(edges) / 2
        self.centers = (edges[1:] + edges[:-1]) / 2
        self.grid = self.centers[:, None] + half[:, None] * roots
        self.half = half
        self.u = 2 * (self.grid - (edges[0] + edges[-1]) / 2) / (edges[-1] - edges[0])

    def normalize(self, density):
        bins = self.half * (density @ self.weights)
        return bins / bins.sum()

    def components(self, par):
        nd, ns, nsm, nphi, shift, width, al, pl, ah, ph, slope, curvature = par
        shape = (width, al, pl, ah, ph)
        return np.array([nd * self.normalize(dscb(self.grid, BD_MASS + shift, *shape)),
                         ns * self.normalize(dscb(self.grid, BS_MASS + shift, *shape)),
                         nsm * self.normalize(np.exp(slope * self.u + curvature * self.u**2)),
                         nphi * self.phi])

    def fit(self, data, *, curved=False, fixed_bs=None, start=None):
        def cost(*par):
            nu = self.components(par).sum(axis=0)
            return float(np.sum(nu - xlogy(data, np.maximum(nu, 1e-200))))

        n = float(data.sum())
        x = (0.65 * n, 0.015 * n, 0.30 * n, 0.035 * n, 0., 0.04, 1.6, 3., 1.6, 3., 0., 0.)
        m = Minuit(cost, *(x if start is None else start), name=NAMES)
        m.errordef = Minuit.LIKELIHOOD
        m.tol = 0.005
        for name in NAMES[:4]:
            m.limits[name] = (0, None)
        # Keep the named cores on their respective sides of the nominal midpoint.
        # This is a label convention for this diagnostic, not an ECAL scale prior.
        max_shift = (BS_MASS - BD_MASS) / 2
        m.limits["mass_shift"] = (-max_shift, max_shift)
        m.limits["width"] = (0.008, 0.15)
        for side in ("low", "high"):
            m.limits[f"alpha_{side}"] = (0.25, 5)
            m.limits[f"power_{side}"] = (1.01, 30.)
        m.limits["slope"] = (-8, 8)
        m.limits["curvature"] = (-8, 8)
        m.fixed["curvature"] = not curved
        if not curved:
            m.values["curvature"] = 0.
        if fixed_bs is not None:
            m.values["bs"] = fixed_bs
            m.fixed["bs"] = True
        m.migrad()
        if not m.valid:
            m.simplex().migrad()
        return m

    def multistart(self, data, *, curved=False, fixed_bs=None, starts=()):
        trials = [self.fit(data, curved=curved, fixed_bs=fixed_bs, start=x) for x in starts]
        if not trials:
            trials = [self.fit(data, curved=curved, fixed_bs=fixed_bs)]
        valid = [t for t in trials if t.valid]
        if not valid:
            raise RuntimeError(f"no valid fit (fixed Bs={fixed_bs})")
        return min(valid, key=lambda t: t.fval)

    def initial_minimum(self, data, curved):
        n = float(data.sum())
        starts = [(n * bd, n * bs, 0.30 * n, 0.035 * n, shift, 0.04, 1.6, 3., 1.6, 3., 0., 0.)
                  for bd, bs, shift in [(0.65, 0.015, 0.), (0.65, 0., 0.), (0.40, 0.24, -0.024)]]
        fit = self.multistart(data, curved=curved, starts=starts)
        # The floated right tail can produce a second basin at large Bs yields.
        for frac in (0., 0.10, 0.24, 0.42):
            prof = self.multistart(data, curved=curved, fixed_bs=frac * n,
                                   starts=(tuple(fit.values), starts[-1]))
            retry = self.fit(data, curved=curved, start=tuple(prof.values))
            if retry.valid and retry.fval < fit.fval:
                fit = retry
        return fit


def profile(spectrum, data, fit, curved):
    best = float(fit.values["bs"])
    cached = {best: fit}

    def q(ns):
        if ns not in cached:
            nearest = min(cached, key=lambda x: abs(x - ns))
            starts = (tuple(cached[nearest].values),)
            if nearest != best:
                starts += (tuple(fit.values),)
            cached[ns] = spectrum.multistart(data, curved=curved, fixed_bs=ns, starts=starts)
        delta = 2 * (cached[ns].fval - fit.fval)
        if delta < -0.02:
            raise RuntimeError(f"profile found better minimum at Bs={ns:.3f}: {delta:.3f}")
        return max(0., delta)

    def interval(level):
        lower = brentq(lambda x: q(x) - level, 0., best, xtol=0.01) if best > 0 and q(0.) > level else 0.
        upper = best + 10.
        while q(upper) < level:
            upper = best + 2 * (upper - best)
        return [lower, brentq(lambda x: q(x) - level, best, upper, xtol=0.01)]

    q0 = q(0.)
    ci68, ci95 = interval(1.), interval(2.705543454095404)
    for x in np.linspace(0, max(ci95[1] * 1.2, best + 4), 31):
        q(float(x))
    return {"q0": q0, "delta_deviance_1_interval": ci68, "delta_deviance_2p71_upper": ci95[1],
            "points": [(ns, q(ns)) for ns in sorted(cached)]}


def analyze(spectrum, data, *, curved=False):
    m = spectrum.initial_minimum(data, curved)
    m.hesse()
    p = tuple(m.values)
    components = spectrum.components(p)
    means = components.sum(axis=0)
    order = [x for x in NAMES if not m.fixed[x]]
    cov = None if m.covariance is None else [[float(m.covariance[i, j]) for j in order] for i in order]
    return m, {
        "values": m.values.to_dict(), "nll": m.fval, "profile": profile(spectrum, data, m, curved),
        "deviance": float(2 * np.sum(xlogy(data, data / means) - (data - means))),
        "covariance_order": order, "covariance": cov,
        "covariance_accurate": bool(m.accurate), "fit_edm": m.fmin.edm,
        "shape_values_near_bound": [name for name in order[4:]
                                    if min(abs(m.values[name] - b) for b in m.limits[name]) < 0.001],
        "components": dict(zip(NAMES[:4], components.tolist(), strict=True)),
    }


def closure(spectrum, counts, nominal, toys):
    rng = np.random.default_rng(20261214)
    null = spectrum.fit(counts, fixed_bs=0., start=tuple(nominal.values))
    if not null.valid:
        raise RuntimeError("invalid null background model for closure")
    # Use the measured equal-efficiency ratio proxy ONLY to set a test injection.
    nproxy = null.values["bd"] / (4. / 0.037)
    checks = []
    for ns in (0., nproxy):
        p = list(null.values)
        p[1] = ns
        means = spectrum.components(p).sum(axis=0)
        a = spectrum.fit(means, start=tuple(null.values))
        fitted, qvals, invalid = [], [], 0
        for _ in range(toys):
            d = rng.poisson(means)
            m = spectrum.fit(d, start=tuple(null.values))
            t = spectrum.fit(d, fixed_bs=ns, start=tuple(m.values))
            if not (m.valid and t.valid) or t.fval < m.fval - 0.02:
                invalid += 1
                continue
            fitted.append(m.values["bs"])
            qvals.append(max(2 * (t.fval - m.fval), 0.))
        checks.append({"injected_bs": ns, "asimov_fit_valid": bool(a.valid), "asimov_fit_bs": a.values["bs"],
                       "toys": toys, "invalid": invalid,
                       "bs_fit_quantiles_16_50_84": np.quantile(fitted, [0.16, 0.5, 0.84]).tolist(),
                       "fraction_q_truth_below_1": float(np.mean(np.array(qvals) <= 1.))})
    return checks


def plot(payload, path):
    import matplotlib.pyplot as plt

    e = np.array(payload["edges_gev"])
    center, n = (e[1:] + e[:-1]) / 2, np.asarray(payload["counts"])
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    left.errorbar(center, n, yerr=np.sqrt(n), fmt=".", color="black", label="Central MC", zorder=5)
    components = np.array(list(payload["nominal"]["components"].values()))
    left.stairs(components.sum(axis=0), e, label="Total fit", color="black", lw=1.2)
    for y, name in zip(components, [r"$B_d$", r"$B_s$", "Smooth", r"$\phi\gamma$ feed"], strict=True):
        left.stairs(y, e, label=name)
    left.legend(frameon=False, fontsize=9)
    left.set(xlabel=r"$m(K\pi\gamma)$ [GeV]", ylabel="Entries / 10 MeV", title="One candidate per event")
    for key, label in (("nominal", "Exponential continuum"), ("curved", "Curved continuum")):
        right.plot(*np.asarray(payload[key]["profile"]["points"]).T, label=label)
    right.axhline(1., ls="--", color="gray", lw=0.8)
    right.axhline(2.70554, ls="--", color="gray", lw=0.8)
    right.legend(frameon=False, fontsize=9)
    right.set(xlabel=r"Profiled $B_s$ yield [events]", ylabel=r"$-2\Delta\log L$", ylim=(0, 4.5),
              title="Floating tails and background yields")
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phi-pilot", type=Path, default=PILOT)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--toys", type=int, default=40)
    args = parser.parse_args()
    src = (REPO / ARCHIVE).read_bytes()
    a = json.loads(src)
    records = a["records"]
    # The rate audit establishes one physical input per output across the slice.
    selected = list(winners(records, {r["file"]: r["file"] for r in records}).values())
    edges = np.linspace(*a["mass_window"], 61)
    data = np.histogram([r["mass"] for r in selected], edges)[0]
    phi, phi_n, bandwidth = phi_shape(args.phi_pilot, edges)
    s = Spectrum(edges, phi)
    m, nominal = analyze(s, data)
    _, curved = analyze(s, data, curved=True)
    labels = Counter("truth_Bd" if r["class"] == "signal" else
                     "phi_like" if "gamma phi(1020)" in r["class"] else "other" for r in selected)
    payload = {
        "scope": "Unweighted central Zbb selected-MC shape fit, not FCC-ee sensitivity. No production or efficiency prior.",
        "model": "Binned extended Poisson; shared DSCB shift, core width and two independent alpha/power tails; fixed nominal mass split. Independent floating Bd, Bs, smooth and phi-cross-feed yields. Nominal log-linear and alternative log-quadratic smooth continuum. Phi shape from pre-BDT independent no-PID reconstruction pilot; not a calibration at this working point.",
        "archive": str(ARCHIVE), "archive_sha256": hashlib.sha256(src).hexdigest(), "cut": a["cut"], "split": a["split"],
        "edges_gev": edges.tolist(), "counts": data.tolist(), "archived_events": len(selected),
        "truth_labels_postfit_only": labels, "phi_pilot": str(args.phi_pilot),
        "phi_kde_entries": phi_n, "phi_kde_bandwidth_gev": bandwidth,
        "nominal": nominal, "curved": curved, "same_model_closure": closure(s, data, m, args.toys),
    }
    args.out.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    plot(payload, args.figure)


if __name__ == "__main__":
    main()
