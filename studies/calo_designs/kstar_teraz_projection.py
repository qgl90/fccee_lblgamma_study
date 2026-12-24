#!/usr/bin/env python3
"""Conditional Tera-Z Bd/Bs mass separation, with one physical Bd rate."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares, minimize_scalar
from scipy.stats import gaussian_kde

from kstar_programme_baseline import REFERENCE
from kstar_route_mass_fit import (ARCHIVE, BD_MASS, BS_MASS, COMPONENTS, NAMES, PILOT, REPO,
                                 ROUTES, RouteSpectrum, histogram, partition, phi_shape, with_values, yields)

# ROOT 6.28/10 label cardinality from the original 440 job sizes and SHA-1 split;
# this is not the exact test fraction for generated signal decays.
TEST_LABELS = 10_989_335


def normalization(reference, census, order, labels, classes, n_z, efficiency_ratio):
    fcc = reference["published_fcc_benchmark"]
    bf = reference["branching_fractions"]
    rate = reference["rate_ratios"]["bs_to_bd_kpi_low"]
    by_order = Counter()
    for r in order["generator_counts"]:
        if abs(r["parent_pdg"]) == 511 and r["daughter_selection"] == "charged_Kpi":
            by_order[r["order"]] += r["count"]
    winners = labels["archived_truth_winners_by_order"]
    if any(winners[r] != classes[r] for r in ROUTES) or winners["not_joined"]:
        raise ValueError("inconsistent selected route counts")
    test_fraction = TEST_LABELS / census["input_events"]
    bd_eff = winners[ROUTES[0]] / by_order[ROUTES[0]] / test_fraction
    if not 0 <= efficiency_ratio * bd_eff <= 1 or not 0 < bd_eff <= 1:
        raise ValueError("unphysical efficiency")
    n_zbb = n_z * fcc["z_hadronic_bf"] * fcc["r_b"]
    bd_gen = n_zbb * 2 * fcc["f_d"] * bf["bd_kstar_gamma"]["value"] * bf["kstar0_charged_kpi"]["value"]
    r_gen = fcc["f_s"] / fcc["f_d"] * rate["value"]
    bs_gen = bd_gen * r_gen
    nd, ns = bd_gen * bd_eff, bs_gen * bd_eff * efficiency_ratio
    w = n_zbb / TEST_LABELS
    frac = winners[ROUTES[0]] / (winners[ROUTES[0]] + winners[ROUTES[1]])
    bs_rate_sigma = np.hypot(rate["stat"][0], rate["syst"][0])
    return {"n_z": n_z, "n_zbb": n_zbb, "test_labels": TEST_LABELS, "split_fraction_proxy": test_fraction,
            "archive_counts": dict(classes), "full_visible_bd_by_route": dict(by_order),
            "bd_selected_efficiency_proxy": bd_eff, "bs_over_bd_efficiency_assumption": efficiency_ratio,
            "mc_selected_exclusive_fraction": frac, "mc_generated_exclusive_fraction": by_order[ROUTES[0]] / sum(by_order.values()),
            "bd_generated_charged": bd_gen, "bs_generated_charged_proxy": bs_gen,
            "bs_over_bd_fiducial_ratio": rate, "bs_generated_ratio": r_gen,
            "bd_selected_once": nd, "bs_selected_proxy": ns, "bd_exclusive_response_share": nd * frac,
            "bd_inclusive_response_share": nd * (1-frac), "archive_zbb_event_weight": w,
            "continuum_proxy": classes["other"] * w, "phi_like_proxy": classes["phi_like"] * w,
            "bs_selected_proxy_rate_uncertainty_only": ns * bs_rate_sigma / rate["value"]}


def deviance_residual(data, mu):
    """Signed sqrt of the Poisson deviance, stable when mu is close to data."""
    positive = data > 0
    residual = np.sqrt(2 * mu)
    d = (mu[positive] - data[positive]) / data[positive]
    small = abs(d) < 1e-3
    value = np.empty_like(d)
    x = d[small]
    value[small] = x*x*(.5 + x*(-1/3 + x*(.25 - x/5)))
    value[~small] = d[~small] - np.log(np.maximum(mu[positive][~small] / data[positive][~small], 1e-100))
    residual[positive] = np.sign(d) * np.sqrt(2 * data[positive] * value)
    return residual


YIELD_BOUNDS = (np.inf, 1., np.inf, np.inf, np.inf)
SHIFT = (BS_MASS - BD_MASS)/2
LO = np.array((0., 0., 0., 0., 0., -SHIFT, .008, .008, .25, .25, .25, .25, 1.01, 1.01, -8., -8.))
HI = np.array((*YIELD_BOUNDS, SHIFT, .15, .15, 6., 6., 6., 6., 30., 30., 8., 8.))
IDX = {k: i for i, k in enumerate(NAMES)}


def fit_profile(spec, data, ctrl, start, fixed, alternatives=()):
    """Only the requested nuisances are fixed; all other rates and tails profile."""
    scale = np.ones_like(start)
    scale[[0, 2, 3, 4]] = max(1., data.sum())
    free = np.array([k not in fixed for k in NAMES])
    ct = ctrl.sum(axis=1, keepdims=True)

    def expand(z):
        p = np.array([fixed.get(k, 0.) for k in NAMES])
        p[free] = z * scale[free]
        return p

    def residual(z):
        p = expand(z)
        shapes = spec.shapes(p)
        return np.concatenate((deviance_residual(data, yields(p) @ shapes),
                               deviance_residual(ctrl, ct*shapes[:2]).ravel()))

    bounds = LO[free] / scale[free], HI[free] / scale[free]
    fits = [least_squares(residual, np.clip(s[free]/scale[free], *bounds), bounds=bounds, x_scale="jac",
                          max_nfev=1800, ftol=1e-8, gtol=1e-8, xtol=1e-8) for s in (start, *alternatives)]
    valid = [f for f in fits if f.success and np.isfinite(f.cost)]
    if not valid:
        raise RuntimeError(f"no converged Asimov fit for {fixed}: {[f.message for f in fits]}")
    best = min(valid, key=lambda f: f.cost)
    return expand(best.x), float(2 * best.cost)


def calibrate(spec, control, other):
    # Condition on the two finite route control counts, not their composition.
    params = np.array((0., .5, 0., 0., 0., 0., .04, .04, 1.5, 1.5, 1.5, 1.5, 3., 3., 0., 0.))
    fixed = dict.fromkeys(NAMES[:5] + NAMES[-2:], 0.)
    variants = tuple(np.array(with_values(params, width_ex=w, width_in=w, alpha_low_ex=a, alpha_low_in=a))
                     for w, a in ((.028, 1.8), (.078, .65)))
    p, dev = fit_profile(spec, np.zeros(len(other)), control, params, fixed, variants)

    def slope_cost(x):
        q = spec.normalize(np.exp(x*spec.u))
        r = deviance_residual(other, other.sum()*q)
        return r @ r

    slope = minimize_scalar(slope_cost, bounds=(-8., 8.), method="bounded")
    if not slope.success:
        raise RuntimeError("continuum calibration did not converge")
    p[IDX["slope"]] = slope.x
    return p, dev, float(slope.fun)


def asimov(spec, p, ctrl, *, fixed_fraction, curved, intervals, fixed_response=False):
    shapes = spec.shapes(p)
    data = yields(p) @ shapes
    controls = ctrl.sum(axis=1, keepdims=True) * shapes[:2]
    fixed = {} if curved else {"curvature": 0.}
    if fixed_fraction:
        fixed["explicit_fraction"] = p[1]
    if fixed_response:
        fixed.update(zip(NAMES[5:14], p[5:14], strict=True))
    ns = p[2]
    # The injected model belongs to the fitted family: its profiled deviance is
    # exactly zero at the injection. Test the null and both local error crossings.
    fits = {float(ns): (p, 0.)}

    def q(n):
        if n not in fits:
            nearest = fits[min(fits, key=lambda x: abs(n-x))][0]
            alt = np.array(with_values(p, explicit_fraction=.72, alpha_high_ex=min(5.9, p[9]*1.1)))
            fits[n] = fit_profile(spec, data, controls, nearest, {**fixed, "bs": n}, (p, alt))
        return fits[n][1]

    q0 = q(0.)
    result = {"q0": q0, "sqrt_q0_conditional": np.sqrt(q0), "null_parameters": dict(zip(NAMES, fits[0.][0], strict=True)),
              "profile_delta_1": None, "relative_profile_half_width": None}
    if intervals:
        step = max(20., ns / max(np.sqrt(q0), 1.))
        hi = ns + step
        while q(hi) < 1.:
            hi = ns + 2*(hi-ns)
        lo = max(0., ns-step)
        while lo > 0 and q(lo) < 1.:
            lo = max(0., ns - 2*(ns-lo))
        upper = brentq(lambda x: q(x)-1., ns, hi, xtol=.05)
        lower = brentq(lambda x: q(x)-1., lo, ns, xtol=.05) if q(lo) > 1. else 0.
        result.update(profile_delta_1=[lower, upper], relative_profile_half_width=(upper-lower)/(2*ns))
    return result


def undetectable_leakage(nd, ns, d, s):
    """Under the null use Nd'=Nd+Ns and D'=(1-lambda)D+lambda S."""
    fraction = ns / (nd + ns)
    return fraction, (nd+ns)*((1-fraction)*d + fraction*s)


def kde_template(m, edges):
    kde = gaussian_kde(m)
    p = np.array([kde.integrate_box_1d(a, b) for a, b in zip(edges[:-1], edges[1:])])
    return p / p.sum()


def run_scenario(spec, base, control, norm, alternative_phi, *, stress):
    p = np.array(with_values(base, bd_total=norm["bd_selected_once"], explicit_fraction=norm["mc_selected_exclusive_fraction"],
                             bs=norm["bs_selected_proxy"], smooth=norm["continuum_proxy"], phi=norm["phi_like_proxy"]))
    main = asimov(spec, p, control, fixed_fraction=True, curved=True, intervals=True)
    variants = {
        "route_fraction_floated": asimov(spec, p, control, fixed_fraction=False, curved=True, intervals=True),
        "bd_response_fixed": asimov(spec, p, control, fixed_fraction=True, curved=True, intervals=True,
                                    fixed_response=True),
    }
    if stress:
        variants["exponential_continuum"] = asimov(spec, p, control, fixed_fraction=True, curved=False, intervals=False)
        variations = {"only_exclusive_response": {"explicit_fraction": 1.},
                      "half_bs_relative_efficiency": {"bs": p[2] / 2}}
        for key, kw in variations.items():
            variants[key] = asimov(spec, np.array(with_values(p, **kw)), control,
                                   fixed_fraction=True, curved=True, intervals=False)
        # Generate a null sample with the archived (17-entry) phi-like shape
        # instead of the pilot shape. No interpretation as a calibrated syst.
        null = np.array(with_values(p, bs=0.))
        shapes = spec.shapes(null)
        data = yields(null) @ shapes + null[4]*(alternative_phi-shapes[-1])
        controls = control.sum(axis=1, keepdims=True) * shapes[:2]
        free, dev = fit_profile(spec, data, controls, null, {"explicit_fraction": p[1]}, (p,))
        _, dev0 = fit_profile(spec, data, controls, free, {"explicit_fraction": p[1], "bs": 0.}, (null,))
        variants["archived_phi_shape_null_stress"] = {"fake_bs_yield": free[2], "minimum_deviance": dev,
                                                      "q0": max(0., dev0-dev)}
    shapes = spec.shapes(p)
    d = p[1]*shapes[0] + (1-p[1])*shapes[1]
    eps, identical = undetectable_leakage(p[0], p[2], d, shapes[2])
    components = yields(p)[:, None]*shapes
    total = components.sum(axis=0)
    maxima = np.flatnonzero((total[1:-1] > total[:-2]) & (total[1:-1] > total[2:])) + 1
    return {"normalization": norm, "nominal": main, "variants": variants,
            "component_bins": dict(zip(COMPONENTS, components.tolist(), strict=True)),
            "total_spectrum_local_max_bins": maxima.tolist(),
            "maximum_bs_fraction_in_a_bin": float(np.max(components[2]/total)),
            "exact_degenerate_signal_like_bd_redistribution": eps,
            "degeneracy_max_bin_difference": float(np.max(abs(identical - p[0]*d - p[2]*shapes[2]))),
            "bd_signal_like_tail_sigma_ceiling_for_5sigma_gaussian": eps / 5.,
            "bd_signal_like_tail_sigma_budget_for_1pct_yield_systematic": .01*p[2]/p[0],
            "bd_signal_like_tail_sigma_budget_for_1pct_ratio_systematic": .01*eps}


def plot(payload, path):
    import matplotlib.pyplot as plt

    x = np.array(payload["edges_gev"])
    counts = payload["scenarios"][0]["component_bins"]
    a, b, s, comb, phi = (np.array(counts[k]) for k in COMPONENTS)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.9), layout="constrained")
    l, r = axes
    l.stairs(a+b+s+comb+phi, x, label="Total", color="black")
    for y, k in ((a, r"$B_d$ explicit-response share"), (b, r"$B_d$ inclusive-response share"), (s, r"$B_s$"),
                 (comb+phi, r"Scaled central $Z\to b\bar b$ background")):
        l.stairs(y, x, label=k)
    l.set(xlabel=r"$m(K\pi\gamma)$ [GeV]", ylabel="Expected entries / bin", yscale="log",
          title=r"Conditional $10^{12}$-Z mass spectrum")
    l.legend(fontsize=7, frameon=False)
    r.stairs(s/(a+b+comb+phi), x)
    for m in (BD_MASS, BS_MASS):
        r.axvline(m, c="gray", lw=.7, ls="--")
    r.set(xlabel=r"$m(K\pi\gamma)$ [GeV]", ylabel=r"$B_s$ / other components", title="Relative size of the suppressed peak")
    fig.savefig(path)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--figure", type=Path, required=True)
    ap.add_argument("--phi-pilot", type=Path, default=PILOT)
    args = ap.parse_args()
    archive = json.loads((REPO/ARCHIVE).read_bytes())
    data = REPO/"docs/data"
    paths = [data/f"kstar_{x}.json" for x in ("generated_census", "generated_channel_order", "selected_routes")]
    reference, census, order, labels = (json.loads(f.read_bytes()) for f in (REPO/REFERENCE, *paths))
    parts = partition(archive["records"], labels["archived_winner_routes"])
    rows = parts[0]+parts[1]
    classes = Counter(r for _, r in rows)
    edges = np.linspace(*archive["mass_window"], 31)
    control = np.array([histogram(rows, edges, r) for r in ROUTES])
    phi, nphi, bw = phi_shape(args.phi_pilot, edges)
    spec = RouteSpectrum(edges, phi)
    base, dev, dev_bg = calibrate(spec, control, histogram(rows, edges, "other"))
    alt_phi = kde_template([m for m, r in rows if r == "phi_like"], edges)
    scenarios = []
    for i, n in enumerate((10**12, reference["published_fcc_benchmark"]["n_z"])):
        norm = normalization(reference, census, order, labels, classes, n, 1.)
        scenarios.append(run_scenario(spec, base, control, norm, alt_phi, stress=i == 0))
        print(f"{n:g} Z: selected Bd={norm['bd_selected_once']:,.0f}, Bs={norm['bs_selected_proxy']:,.0f}", flush=True)
    payload = {"scope": "Conditional same-model Asimov exercise, not a detector or physics sensitivity. The Bd route fractions split one physical rate into alternative response components. Bs efficiency and line-shape transfer are not measured at the archived working point. Only the selected central Zbb backgrounds are scaled.",
               "source_sha256": {str(p.relative_to(REPO)): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in (REPO/REFERENCE, REPO/ARCHIVE, *paths)},
               "calibration": {"parameters": dict(zip(NAMES, base, strict=True)), "route_control_deviance": dev,
                               "continuum_deviance": dev_bg, "phi_pilot_entries": nphi, "phi_pilot_bandwidth_gev": bw},
               "edges_gev": edges.tolist(), "scenarios": scenarios}
    args.out.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n")
    plot(payload, args.figure)


if __name__ == "__main__":
    main()
