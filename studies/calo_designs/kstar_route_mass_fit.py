#!/usr/bin/env python3
"""Refit the archived Kπγ sample with independently floated Bd generator routes."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from iminuit import Minuit
import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy

from kstar_bd_rate_audit import ARCHIVE, REPO, winners
from kstar_mass_fit import BD_MASS, BS_MASS, PILOT, Spectrum, dscb, phi_shape

ROUTES = ("Kstar_first", "photon_first")
COMPONENTS = ("bd_exclusive", "bd_inclusive", "bs", "smooth", "phi")
NAMES = ("bd_total", "explicit_fraction", "bs", "smooth", "phi", "shift", "width_ex", "width_in",
         "alpha_low_ex", "alpha_high_ex", "alpha_low_in", "alpha_high_in", "power_low", "power_high",
         "slope", "curvature")
SALT = b"kstar two-route shape controls v1:"


def partition(records, labels):
    # Status mapping was verified one-to-one by the generated census. Hash whole files,
    # not rows, to keep all candidates and controls of a physical input together.
    index = {(r["file"], r["entry"]): r for r in labels}
    selected = winners(records, {r["file"]: r["file"] for r in records})
    signal = {key for key, r in selected.items() if r["class"] == "signal"}
    if len(index) != len(labels) or set(index) != signal:
        raise ValueError("route labels do not cover precisely the truth winners")
    parts = [[], []]
    for key, r in sorted(selected.items()):
        label = index.get(key)
        if label and (label["route"] not in ROUTES or
                      (label["event_entry"], label["slot"]) != (r["event_entry"], r["slot"])):
            raise ValueError(f"mismatched Bd route key: {key}")
        route = label["route"] if label else "phi_like" if "gamma phi(1020)" in r["class"] else "other"
        half = hashlib.sha256(SALT + Path(r["file"]).name.encode()).digest()[0] & 1
        parts[half].append((r["mass"], route))
    return parts


def poisson_nll(data, means):
    # NLL relative to the saturated model, also valid for fractional Asimov bins.
    return float(np.sum(means - data + xlogy(data, data / np.maximum(means, 1e-100))))


def converged(m):
    # A flat nuisance direction can invalidate Hesse without invalidating the
    # likelihood minimum. Use the EDM for profiles and report Hesse separately.
    f = m.fmin
    return (np.isfinite(f.fval) and not f.has_reached_call_limit
            and 0 <= f.edm <= f.edm_goal)


class RouteSpectrum(Spectrum):
    def shapes(self, par, merged=False):
        _, _, _, _, _, shift, we, wi, ale, ahe, ali, ahi, pl, ph, slope, curve = par
        ex, inc = (we, ale, pl, ahe, ph), (wi, ali, pl, ahi, ph)
        a = self.normalize(dscb(self.grid, BD_MASS + shift, *ex))
        b = a if merged else self.normalize(dscb(self.grid, BD_MASS + shift, *inc))
        s = self.normalize(dscb(self.grid, BS_MASS + shift, *ex))
        smooth = self.normalize(np.exp(slope * self.u + curve * self.u**2))
        return np.array([a, b, s, smooth, self.phi])

    def fit(self, data, controls, *, curved=False, merged=False, constraints=None, starts=()):
        control_totals = controls.sum(axis=1, keepdims=True)

        def cost(*p):
            shapes = self.shapes(p, merged)
            obs = yields(p) @ shapes
            return poisson_nll(data, obs) + poisson_nll(controls, control_totals * shapes[:2])

        n = float(data.sum())
        default = (0.70*n, 0.50, 0.01*n, 0.26*n, 0.04*n, 0., 0.043, 0.052,
                   1.25, 1.5, 1.25, 1.5, 3., 3., 0., 0.)
        valid = []
        for start in starts or (default,):
            m = Minuit(cost, *start, name=NAMES)
            m.errordef = Minuit.LIKELIHOOD
            m.tol = 0.01
            for key in ("bd_total", "bs", "smooth", "phi"):
                m.limits[key] = (0, None)
            m.limits["explicit_fraction"] = (0, 1)
            half_gap = (BS_MASS - BD_MASS) / 2
            m.limits["shift"] = (-half_gap, half_gap)
            for key in ("width_ex", "width_in"):
                m.limits[key] = (0.008, 0.15)
            for key in NAMES[8:12]:
                m.limits[key] = (0.25, 6)
            for key in ("power_low", "power_high"):
                m.limits[key] = (1.01, 30)
            for key in ("slope", "curvature"):
                m.limits[key] = (-8, 8)
            fixed = {} if curved else {"curvature": 0.}
            if merged:
                fixed.update(explicit_fraction=1., width_in=0.05, alpha_low_in=1.5, alpha_high_in=1.5)
            fixed.update(constraints or {})
            for key, value in fixed.items():
                m.values[key], m.fixed[key] = value, True
            m.migrad(ncall=5000)
            if not (m.valid or converged(m)):
                m.simplex(ncall=1600).migrad(ncall=5000)
            if m.valid or converged(m):
                valid.append(m)
        if not valid:
            raise RuntimeError(f"no valid minimum: {constraints}")
        return min(valid, key=lambda x: x.fval)


def yields(p):
    bd, f, bs, smooth, phi = p[:5]
    return np.array((bd*f, bd*(1-f), bs, smooth, phi))


def with_values(params, **changes):
    return tuple(changes.get(k, x) for k, x in zip(NAMES, params, strict=True))


def fit_and_profile(spec, data, ctrl, *, curved=False, merged=False):
    def run(starts=(), **fixed):
        return spec.fit(data, ctrl, curved=curved, merged=merged, constraints=fixed, starts=starts)

    first = run()
    seeds = (tuple(first.values),
             with_values(first.values, explicit_fraction=.15, bs=.18*data.sum()),
             with_values(first.values, explicit_fraction=.85, bs=.03*data.sum(), power_low=3., power_high=3.))
    fit = run(seeds)
    # Weakly identified fractions and peak yields produce disconnected optimizer basins.
    anchors = [("bs", 0.), ("bs", float(data.sum()*.20))]
    if not merged:
        anchors += [("explicit_fraction", 0.), ("explicit_fraction", 1.)]
    for key, value in anchors:
        p = run((tuple(fit.values), seeds[-1]), **{key: value})
        f = run((with_values(p.values, **{key: np.clip(value, .01, .99) if key == "explicit_fraction"
                                        else max(.1, value)}), tuple(fit.values)))
        if f.fval < fit.fval:
            fit = f

    for _ in range(3):
        cache = {"bs": {float(fit.values["bs"]): fit},
                 "explicit_fraction": {float(fit.values["explicit_fraction"]): fit}}
        improved = fit

        def delta(key, x):
            nonlocal improved
            points = cache[key]
            if x not in points:
                nearest = points[min(points, key=lambda v: abs(v-x))]
                start = (tuple(nearest.values),) if nearest is fit else (tuple(nearest.values), tuple(fit.values))
                points[x] = run(start, **{key: x})
                if points[x].fval < improved.fval - 0.01:
                    improved = points[x]
            return max(0., 2*(points[x].fval - fit.fval))

        nbs = float(fit.values["bs"])
        q0 = delta("bs", 0.)
        upper = nbs + 10.
        while delta("bs", upper) < 2.70554:
            upper = nbs + 2*(upper-nbs)
        for x in np.linspace(0, upper, 16):
            delta("bs", float(x))
        lo68 = brentq(lambda x: delta("bs", x)-1., 0., nbs, xtol=.05) if q0 > 1 else 0.
        hi68 = brentq(lambda x: delta("bs", x)-1., nbs, upper, xtol=.05)
        hi95 = brentq(lambda x: delta("bs", x)-2.70554, nbs, upper, xtol=.05)
        fraction = [] if merged else [(float(x), delta("explicit_fraction", float(x))) for x in np.linspace(0, 1, 9)]
        if improved is fit:
            break
        fit = run((tuple(improved.values), tuple(fit.values)))
    else:
        raise RuntimeError("could not stabilize the global minimum across profile branches")

    edm, minuit_valid = fit.fmin.edm, bool(fit.valid)
    fit.hesse()
    p = tuple(fit.values)
    components = yields(p)[:, None] * spec.shapes(p, merged)
    cov = None
    if fit.covariance is not None and np.isfinite(np.asarray(fit.covariance)).all():
        bd, f = p[:2]
        j = np.array([[f, bd, 0, 0, 0], [1-f, -bd, 0, 0, 0], *np.eye(5)[2:].tolist()])
        cov = (j @ np.asarray(fit.covariance)[:5, :5] @ j.T).tolist()
    return fit, {
        "parameters": fit.values.to_dict(), "yields": dict(zip(COMPONENTS, yields(p).tolist(), strict=True)),
        "component_bins": dict(zip(COMPONENTS, components.tolist(), strict=True)),
        "q0": q0, "profile_delta_1": [lo68, hi68], "profile_delta_2p71_upper": hi95,
        "bs_profile": [(x, delta("bs", x)) for x in sorted(cache["bs"])],
        "explicit_fraction_profile": fraction, "yield_covariance_order": COMPONENTS,
        "yield_covariance": cov, "accurate_hesse": bool(fit.accurate),
        "migrad_valid": minuit_valid, "migrad_edm": edm,
        "parameters_at_bounds": [k for k in NAMES if not fit.fixed[k] and
                                  min(abs(fit.values[k]-v) for v in fit.limits[k]) < 0.002],
        "spectrum_deviance": 2*poisson_nll(data, components.sum(axis=0)),
    }


def injection(spec, data, controls, best, nbs):
    null = spec.fit(data, controls, constraints={"bs": 0.}, starts=(tuple(best.values),))
    base = tuple(null.values)
    shapes = spec.shapes(base)
    a = yields(base) @ shapes + nbs*shapes[2]
    control_asimov = controls.sum(axis=1, keepdims=True) * shapes[:2]
    m = spec.fit(a, control_asimov, starts=(with_values(base, bs=.5*nbs), tuple(best.values)))
    # Inject into the actual held-out histogram as a separate shape-transport stress test.
    real = spec.fit(data + nbs*shapes[2], controls, starts=(tuple(best.values), tuple(m.values)))
    wider = spec.shapes(with_values(base, width_ex=base[NAMES.index("width_ex")]*1.2))[2]
    stress = spec.fit(data + nbs*wider, controls, starts=(tuple(real.values), tuple(best.values)))
    return {"injected_bs": nbs, "asimov_bs": m.values["bs"],
            "shift_of_held_out_best_fit": real.values["bs"]-best.values["bs"],
            "shift_for_20pct_wider_bs_injection": stress.values["bs"]-best.values["bs"]}


def histogram(rows, edges, route=None):
    return np.histogram([m for m, r in rows if route is None or r == route], edges)[0]


def plot(payload, path):
    import matplotlib.pyplot as plt

    edges = np.asarray(payload["edges_gev"])
    centers = (edges[1:] + edges[:-1])/2
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.1), layout="constrained")
    for i, (row, fold) in enumerate(zip(axes, payload["folds"], strict=True)):
        left, right = row
        n = np.asarray(fold["counts"])
        left.errorbar(centers, n, yerr=np.sqrt(n), fmt=".", color="black", label="Held-out MC")
        bins = fold["two_route"]["component_bins"]
        left.stairs(np.sum(list(bins.values()), axis=0), edges, color="black", lw=1.2)
        for k, name in zip(COMPONENTS, (r"$B_d$ exclusive", r"$B_d$ inclusive", r"$B_s$", "Continuum", r"$\phi\gamma$ feed"), strict=True):
            left.stairs(bins[k], edges, label=name, lw=1.3)
        left.set(title=f"Fold {i}: {n.sum()} events", xlabel=r"$m(K\pi\gamma)$ [GeV]", ylabel="Entries / bin")
        for key, label in (("two_route", "Two Bd routes"), ("curved", "Two + curved background"), ("merged", "Merged Bd")):
            right.plot(*np.array(fold[key]["bs_profile"]).T, label=label)
        right.axhline(1., ls="--", color="gray", lw=.7)
        right.axhline(2.70554, ls="--", color="gray", lw=.7)
        right.set(xlabel=r"Profiled $B_s$ events", ylabel=r"$-2\Delta\log L$", ylim=(0, 4.5))
    axes[0, 0].legend(fontsize=8, frameon=False)
    axes[0, 1].legend(fontsize=8, frameon=False)
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--routes", type=Path, required=True)
    parser.add_argument("--phi-pilot", type=Path, default=PILOT)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    args = parser.parse_args()
    src = (REPO / ARCHIVE).read_bytes()
    route_bytes = args.routes.read_bytes()
    a = json.loads(src)
    parts = partition(a["records"], json.loads(route_bytes)["archived_winner_routes"])
    edges = np.linspace(*a["mass_window"], 31)
    phi, nphi, bandwidth = phi_shape(args.phi_pilot, edges)
    spec = RouteSpectrum(edges, phi)
    folds = []
    for i, (fit_rows, control_rows) in enumerate((parts, parts[::-1])):
        data = histogram(fit_rows, edges)
        ctrl = np.array([histogram(control_rows, edges, r) for r in ROUTES])
        best, fit = fit_and_profile(spec, data, ctrl)
        _, curved = fit_and_profile(spec, data, ctrl, curved=True)
        _, merged = fit_and_profile(spec, data, ctrl, merged=True)
        folds.append({"counts": data.tolist(), "control_counts": dict(zip(ROUTES, ctrl.tolist(), strict=True)),
                      "held_out_truth_postfit": dict(Counter(r for _, r in fit_rows)), "two_route": fit,
                      "curved": curved, "merged": merged, "injections": [injection(spec, data, ctrl, best, n) for n in (0., 10.)]})
        print(f"Fold {i}: {int(data.sum())} events, Bs={fit['yields']['bs']:.2f}, q0={fit['q0']:.3f}", flush=True)
    payload = {"scope": "Unweighted central MC; fold exchange is a robustness check, not an independent combination or a physical sensitivity.",
               "model": "Extended Poisson mass fit plus two independent Bd control shape likelihoods, with no yield constraints from controls. Independent route widths and tail transitions, shared floating mass offset and both tail powers. Bs response transferred from exclusive Bd at fixed nominal mass gap. Floating nonnegative background yields and slope; curved alternative also floats curvature.",
               "archive_sha256": hashlib.sha256(src).hexdigest(), "routes_sha256": hashlib.sha256(route_bytes).hexdigest(),
               "fold_salt": SALT.decode(), "bdt": a["cut"], "edges_gev": edges.tolist(), "phi_pilot": str(args.phi_pilot),
               "phi_entries": nphi, "phi_bandwidth_gev": bandwidth, "folds": folds}
    args.out.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    plot(payload, args.figure)


if __name__ == "__main__":
    main()
