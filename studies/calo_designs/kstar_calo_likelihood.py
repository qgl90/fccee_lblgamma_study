"""Binned simultaneous Kπγ Asimov fit with optional finite-MC shape controls."""
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq, least_squares
from scipy.special import softmax

from kstar_teraz_projection import deviance_residual


def multinomial_covariance(p):
    return np.diag(p) - np.outer(p, p)


def deviance_derivative(data, mean, residual):
    # derivative of the signed root deviance; at equality its limit is 1/sqrt(n)
    out = 1 / np.sqrt(data)
    mask = abs(mean - data) > 1e-7 * data
    out[mask] = ((mean[mask] - data[mask]) / mean[mask]) / residual[mask]
    return out


class CaloSpectrum:
    def __init__(self, counts, yields, smooth, phi, u):
        self.counts = np.asarray(counts, dtype=float)
        if np.any(self.counts <= 0):
            raise ValueError("signal MC has an empty bin; use a coarser common mass grid")
        self.mc = self.counts.sum(axis=1)
        self.signal = self.counts / self.mc[:, None]
        self.yields = np.asarray(yields, dtype=float)
        self.u = np.stack((u, u*u), axis=1)
        self.log_smooth = np.log(smooth)
        self.phi = phi
        self.components = self.yields[:, None] * np.vstack((self.signal, smooth, phi))
        self.data = self.components.sum(axis=0)

    def covariance(self, float_shapes):
        """Local profiled yield covariance via the multinomial template Schur complement."""
        design = np.vstack((self.signal, self.components[2:] / self.yields[2:, None],
                            self.components[2] * (self.u - (self.components[2] @ self.u) / self.yields[2]).T)).T
        v = np.diag(self.data)
        if float_shapes:
            for p, n, m in zip(self.signal, self.yields[:2], self.mc, strict=True):
                v += (n*n/m) * multinomial_covariance(p)
        return np.linalg.inv(design.T @ np.linalg.solve(v, design))[:2, :2]

    def conditional_deviance(self, ns, float_shapes):
        """Profile at Ns=ns. Background rates, slope and curvature always float."""
        data, nd = self.data, self.yields[0]
        if ns == self.yields[1]:
            return 0.
        # Orthonormal contrasts of sqrt(p) remove the normalization mode.
        # Scale log-weights so the local Fisher information of each control is I.
        which = range(2 if ns else 1) if float_shapes else ()
        spectra = [(self.signal[i], null_space(np.sqrt(self.signal[i])[None, :]) / np.sqrt(self.counts[i])[:, None])
                   for i in which]
        pars = 5 + len(spectra) * (len(data)-1)
        rate_scale = self.yields[[0, 2, 3]]
        start = np.zeros(pars)
        start[0] = (self.yields[1] - ns) / nd

        def evaluate(x, jacobian):
            rates = np.insert(rate_scale * (1 + x[:3]), 1, ns)
            smooth = softmax(self.log_smooth + self.u @ x[3:5])
            shapes = np.vstack((self.signal, smooth, self.phi))
            m = len(data)
            for i, (p, basis) in enumerate(spectra):
                a = 5 + i*(m-1)
                shapes[i] = softmax(np.log(p) + basis @ x[a:a+m-1])
            means = rates @ shapes
            control_means = self.mc[:len(spectra), None] * shapes[:len(spectra)]
            res = deviance_residual(data, means)
            ctr = deviance_residual(self.counts[:len(spectra)], control_means)
            if not jacobian:
                return np.concatenate((res, ctr.ravel()))
            j = np.zeros((len(data) + ctr.size, pars))
            j[:m, :3] = shapes[[0, 2, 3]].T * rate_scale
            j[:m, 3:5] = rates[2] * smooth[:, None] * (self.u - smooth @ self.u)
            for i, (_, basis) in enumerate(spectra):
                a = 5 + i*(m-1)
                q = shapes[i]
                dp = q[:, None] * (basis - q @ basis)
                j[:m, a:a+m-1] = rates[i] * dp
                j[(i+1)*m:(i+2)*m, a:a+m-1] = (self.mc[i] * deviance_derivative(
                    self.counts[i], control_means[i], ctr[i]))[:, None] * dp
            j[:m] *= deviance_derivative(data, means, res)[:, None]
            return j

        lo, hi = np.full(pars, -np.inf), np.full(pars, np.inf)
        lo[:3] = -1.
        lo[3:5], hi[3:5] = -8., 8.
        start[0] = max(start[0], -.95)
        fit = least_squares(lambda x: evaluate(x, False), start, jac=lambda x: evaluate(x, True),
                            bounds=(lo, hi), x_scale="jac", ftol=1e-9, xtol=1e-10, gtol=1e-8, max_nfev=500)
        if not fit.success:
            raise RuntimeError(f"profile failed at Ns={ns:g}: {fit.message}")
        return 2 * float(fit.cost)

    def sensitivity(self, *, float_shapes):
        nd, ns = self.yields[:2]
        cov = self.covariance(float_shapes)
        sd = np.sqrt(np.diag(cov))
        grad = np.array([-1/nd, 1/ns])  # log(Ns/Nd)
        q0 = self.conditional_deviance(0., float_shapes)

        def q(n):
            return self.conditional_deviance(n, float_shapes) - 1.

        low = brentq(q, 0., ns, xtol=.1) if q0 > 1 else 0.
        high = ns + sd[1]
        while q(high) < 0:
            high = ns + 2*(high-ns)
        high = brentq(q, ns, high, xtol=.1)
        return {"q0": q0, "sqrt_q0": np.sqrt(q0), "bs_profile_delta_1": [low, high],
                "relative_local_bd": sd[0]/nd, "relative_local_bs": sd[1]/ns,
                "relative_local_bs_over_bd": np.sqrt(grad @ cov @ grad),
                "yield_covariance_bd_bs": cov.tolist(), "yield_correlation": cov[0, 1]/(sd[0]*sd[1])}
