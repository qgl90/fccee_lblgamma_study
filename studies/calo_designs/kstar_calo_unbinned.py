#!/usr/bin/env python3
"""Continuous extended-likelihood Asimov fit of forced Bd and Bs mass shapes."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline, PchipInterpolator
from scipy.optimize import brentq, least_squares
from scipy.special import roots_legendre, softmax
from scipy.stats import gaussian_kde

from kstar_calo_likelihood import deviance_derivative
from kstar_calo_templates import read_signal
from kstar_calo_teraz import BASELINE, DETECTORS, RECO, STUDY, plot
from kstar_mass_fit import KSTAR_MASS, REPO
from kstar_teraz_projection import deviance_residual


class ContinuousSpectrum:
    """Quadrature of the unbinned Poisson-process log likelihood, not mass-bin counts."""
    def __init__(self, points, weights, density, rates, mc, knot_step):
        self.y = rates
        self.p = density * weights
        self.p /= self.p.sum(axis=1, keepdims=True)
        self.data = rates @ self.p
        self.mc = mc
        self.z = np.stack((points, points**2), axis=1)
        edges = np.r_[np.repeat(-1., 4), np.arange(-1.+knot_step, 1.-1e-9, knot_step), np.repeat(1., 4)]
        spline = BSpline.design_matrix(points, edges, 3).toarray()
        self.basis = []
        for p, m in zip(self.p[:2], mc, strict=True):
            c = spline - p @ spline
            _, s, vt = np.linalg.svd(np.sqrt(m*p[:, None])*c, full_matrices=False)
            self.basis.append(c @ (vt[:-1].T / s[:-1]))  # normalization is the sole null spline direction
        # Allow the continuous Bs-like tail deformation as an exact null direction of the mass term.
        self.alias = self.p[1] - self.p[0]
        self.alias_scale = 1 / np.sqrt(mc[0]*np.sum(self.alias**2/self.p[0]))
        self.alias_low = -.99 * min(self.p[0, self.alias > 0]/self.alias[self.alias > 0]) / self.alias_scale

    def problem(self, floated):
        n = len(self.data)
        dims = (7 + sum(x.shape[1] for x in self.basis)) if floated else 6
        observed_aux = self.p[:2]*self.mc[:, None] if floated else np.empty((0, n))
        observed = np.r_[self.data, observed_aux.ravel()]
        lo = np.full(dims, -np.inf); hi = np.full(dims, np.inf)
        lo[:4] = -1.
        lo[4:6], hi[4:6] = -8., 8.
        if floated:
            lo[6], hi[6] = self.alias_low, .999/self.alias_scale

        def calc(x, jacobian):
            rates = self.y*(1+x[:4])
            p = self.p.copy()
            p[2] = softmax(np.log(p[2]) + self.z @ x[4:6])
            derivatives = []
            offset = 7
            if floated:
                p[0] += x[6]*self.alias_scale*self.alias
                for i, b in enumerate(self.basis):
                    p0 = p[i].copy()
                    # Saturate extreme log-density ratios far outside the calibrated region.
                    # Sparse KDE tails otherwise let trial optimizer steps underflow.
                    t = np.tanh((b @ x[offset:offset+b.shape[1]])/40.)
                    p[i] = softmax(np.log(p0) + 40.*t)
                    dl = (1.-t*t)[:, None]*b
                    derivatives.append(p[i, :, None]*(dl-p[i] @ dl))
                    if i == 0:
                        dlog = self.alias_scale*self.alias/p0
                        da = p[i]*(dlog - p[i] @ dlog)
                    offset += b.shape[1]
            means = rates @ p
            mu = np.r_[means, (p[:2]*self.mc[:, None]).ravel()] if floated else means
            res = deviance_residual(observed, mu)
            if not jacobian:
                return res
            j = np.zeros((len(observed), dims))
            j[:n, :4] = p.T*self.y
            j[:n, 4:6] = rates[2]*p[2, :, None]*(self.z-p[2] @ self.z)
            if floated:
                j[:n, 6], j[n:2*n, 6] = rates[0]*da, self.mc[0]*da
                offset = 7
                for i, d in enumerate(derivatives):
                    s = slice(offset, offset+d.shape[1])
                    j[:n, s] = rates[i]*d
                    j[(i+1)*n:(i+2)*n, s] = self.mc[i]*d
                    offset += d.shape[1]
            return j * deviance_derivative(observed, mu, res)[:, None]

        return calc, dims, lo, hi

    def sensitivity(self, floated):
        calc, dims, lo, hi = self.problem(floated)
        j = calc(np.zeros(dims), True)
        # Fit yield units are fractional; covariance entries transformed back to event units below.
        _, r = np.linalg.qr(j, mode="reduced")
        ri = np.linalg.solve(r, np.eye(dims))[:2]
        cov = ri @ ri.T
        ns = self.y[1]
        free = np.arange(dims) != 1
        alias = ns/(self.y[0]+ns)
        starts = {ns: np.zeros(dims-1)}

        def q(n):
            if n == ns:
                return 0.
            x = np.zeros(dims)
            x[1] = n/ns-1.
            x[0] = max(-.95, (ns-n)/self.y[0])

            def par(v):
                x[free] = v
                return x

            initial = x[free].copy()
            nearest = min(starts, key=lambda prev: abs(n-prev))
            guesses = [initial if nearest == ns else starts[nearest]]
            if n == 0 and floated:
                alternative = initial.copy()
                alternative[5] = alias/self.alias_scale
                guesses.append(alternative)
            def solve(v, steps):
                return least_squares(lambda z: calc(par(z), False), v, jac=lambda z: calc(par(z), True)[:, free],
                                     bounds=(lo[free], hi[free]), x_scale="jac", max_nfev=steps,
                                     ftol=1e-9, gtol=1e-8, xtol=1e-10)

            fits = [solve(v, 600) for v in guesses]
            if not any(f.success for f in fits):
                fits.append(solve(initial, 1800))
            valid = [f for f in fits if f.success]
            if not valid:
                raise RuntimeError(f"unbinned profile did not converge at Ns={n:g}")
            best = min(valid, key=lambda f: f.cost)
            starts[n] = best.x
            return 2*float(best.cost)

        q0 = q(0.)
        if floated:
            aux = deviance_residual(self.mc[0]*self.p[0], self.mc[0]*(self.p[0]+alias*self.alias))
            if q0 > aux @ aux + 1e-5:
                raise RuntimeError("null fit worse than exact signal-like tail null")
        low = brentq(lambda n: q(n)-1, 0., ns, xtol=.1) if q0 > 1. else 0.
        high = ns*(1+np.sqrt(cov[1,1]))
        while q(high) < 1.:
            high = ns + 2*(high-ns)
        high = brentq(lambda n: q(n)-1, ns, high, xtol=.1)
        contrast = np.array([-1., 1.])
        return {"sqrt_q0": np.sqrt(q0), "q0": q0, "bs_profile_delta_1": [low, high],
                "relative_local_bd": np.sqrt(cov[0,0]), "relative_local_bs": np.sqrt(cov[1,1]),
                "relative_local_bs_over_bd": np.sqrt(contrast @ cov @ contrast),
                "yield_covariance_bd_bs": (cov*self.y[:2, None]*self.y[None, :2]).tolist()}


def continuous_asimov(kdes, continuum, phi, yields, n_mc, order=256, knot_step=.1):
    u, w = roots_legendre(order)
    density = np.vstack((*(k(5.3+.3*u) for k in kdes), continuum(u), phi(5.3+.3*u)))
    model = ContinuousSpectrum(u, w, density, yields, n_mc, knot_step)
    return {"fixed_shapes": model.sensitivity(False), "floating_shapes_with_mc_only": model.sensitivity(True)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage1", type=Path, default=REPO/"outputs/studies/sig_v5_calo_v3_kst/stage1")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--figure", type=Path, required=True)
    args = ap.parse_args()
    names = ["nominal", *(d["name"] for d in json.loads((REPO/DETECTORS).read_text())["designs"])]
    archive = json.loads((REPO/BASELINE).read_text())
    exposure = archive["scenarios"][0]
    norm = exposure["normalization"]
    yields = np.array([norm[k] for k in ("bd_selected_once", "bs_selected_proxy", "continuum_proxy", "phi_like_proxy")])
    edges = np.asarray(archive["edges_gev"])
    # Keep the archived phi-background bin integrals; the CDF spline is continuous.
    phi_cdf = PchipInterpolator(edges, np.r_[0., np.cumsum(exposure["component_bins"]["phi"])/yields[3]])
    phi = phi_cdf.derivative()
    slope = archive["calibration"]["parameters"]["slope"]

    def continuum(u):
        return np.exp(slope*u)

    sample = [read_signal(args.stage1/s, names, edges, keep_masses=True, kpi_half_window=.10)
              for s in ("bd2kstgamma", "bs2kstgamma")]
    masses = [s.pop("masses") for s in sample]
    result = {}
    for d in names:
        signal = [s[d] for s in masses]
        kdes = [gaussian_kde(m) for m in signal]
        n_mc = np.array([m.size for m in signal])
        row = continuous_asimov(kdes, continuum, phi, yields, n_mc)
        check = continuous_asimov(kdes, continuum, phi, yields, n_mc, order=512)
        if max(abs(check[k]["sqrt_q0"]-row[k]["sqrt_q0"]) for k in check) > .04:
            raise RuntimeError(f"unbinned quadrature resolution failed for {d}")
        order_256_q0 = row["floating_shapes_with_mc_only"]["q0"]
        row = check
        row["integration_check_order_256_q0"] = order_256_q0
        smooth_cdf = np.r_[0., np.cumsum(exposure["component_bins"]["smooth"])/yields[2]]
        pieces = [np.array([k.integrate_box_1d(a, b) for a, b in zip(edges[:-1], edges[1:])]) for k in kdes]
        pieces.extend((np.diff(smooth_cdf), np.diff(phi_cdf(edges))))
        row["component_bins"] = {k: (h*n/h.sum()).tolist() for k, h, n in zip(
            ("bd", "bs", "continuum", "phi_like"), pieces, yields, strict=True)}
        fixed, float_mc = row["fixed_shapes"], row["floating_shapes_with_mc_only"]
        result[d] = row
        print(f"{d}: sqrt(q0) fixed={fixed['sqrt_q0']:.2f}, MC-profiled={float_mc['sqrt_q0']:.2f}", flush=True)
    payload = {"scope": "Conditional extended unbinned Asimov projection, not a fit to collision data. Signal KDEs from individual Stage-1 ranked MC winners. Absolute efficiencies and background shapes are the common archival benchmark, not a per-detector measurement. Bd model has only the forced exclusive route.",
               "normalization": norm, "kpi_window_gev": [KSTAR_MASS-.10, KSTAR_MASS+.10],
               "mass_window_gev": [float(edges[0]), float(edges[-1])], "plot_edges_gev": edges.tolist(),
               "template_method": "Gaussian KDE Scott bandwidth; continuous log-spline morphs at 30 MeV knots plus exact Bs-like admixture of Bd. Shape-only MC auxiliary expected log likelihood. 512-point Gauss-Legendre quadrature of continuous expected likelihood.",
               "stage1_samples": dict(zip(("bd2kstgamma", "bs2kstgamma"), sample, strict=True)),
               "source_sha256": {str(p): hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in (DETECTORS, BASELINE, STUDY, *RECO)},
               "designs": result}
    args.out.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n")
    plot({d: {"primary": row} for d, row in result.items()}, edges, args.figure, linear=True)


if __name__ == "__main__":
    main()
