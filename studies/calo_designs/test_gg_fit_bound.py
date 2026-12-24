"""With the B0 yield at its zero bound the other yields must still reach their minimum."""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gg_toy_fit import fit  # noqa: E402


def test_bounded_fit_matches_scipy():
    x = np.linspace(4.7, 6.0, 60)
    def peak(m):
        y = np.exp(-.5 * ((x - m) / .12) ** 2)
        return y / y.sum()
    z = np.exp(-x)
    z /= z.sum()
    t = (peak(5.28), peak(5.37), z)
    expected = {"B0": 300., "Bs": 2000., "Z": 40000., "zbb": 40000., "pi0pi0": 0., "pi0_template": np.ones(60) / 60}
    rng = np.random.default_rng(7)
    at_bound = 0
    for _ in range(40):
        n = rng.poisson(2000 * t[1] + 40000 * t[2]).astype(float)
        th, _ = fit(n, t, expected)
        def nll(p):
            mu = p[0] * t[0] + p[1] * t[1] + p[2] * t[2]
            return float(np.sum(mu - n * np.log(mu)))
        ref = minimize(nll, [100., 2000., 40000.], method="L-BFGS-B", bounds=[(0, None), (0, None), (1, None)],
                       options=dict(ftol=1e-15, gtol=1e-9, maxiter=5000))
        at_bound += th[0] == 0
        assert nll(th) <= ref.fun + 1e-3
    assert at_bound > 5
