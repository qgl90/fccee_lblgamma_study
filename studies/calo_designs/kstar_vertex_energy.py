"""Linear photon-energy constraint at a fixed local detector linearization.

The caller must propagate measured track, vertex and photon uncertainties to
residual space (including correlations) and validate that linearization.
Neither the direction nor the uncertainty model uses a B mass hypothesis.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class EnergyFit:
    energy: float
    sigma: float
    chi2: float
    ndof: int


def fit_energy(visible_perp, photon_perp, covariance, *, ecal_energy=None) -> EnergyFit | None:
    """Fit energy using two transverse components and optionally measured ECAL energy.

    `visible_perp` is the visible hadronic momentum projected transverse to
    the reconstructed B flight direction.
    `covariance` is for (-pV_x, -pV_y[, E_ECAL]) with the projection and
    direction errors already propagated locally to the residual. Zero
    transverse photon direction with no ECAL measurement is unidentifiable.
    Negative fitted energy is retained for the caller's closure diagnostics.
    """
    y = -np.asarray(visible_perp, dtype=float)
    h = np.asarray(photon_perp, dtype=float)
    if y.shape != (2,) or h.shape != (2,):
        raise ValueError("expected two components in the plane transverse to the B direction")
    if ecal_energy is not None:
        y = np.append(y, ecal_energy)
        h = np.append(h, 1.0)
    cov = np.asarray(covariance, dtype=float)
    if (cov.shape != (len(y), len(y)) or not np.allclose(cov, cov.T)
            or not all(np.isfinite(param).all() for param in (y, h, cov))):
        raise ValueError("expected finite measurements and matching symmetric covariance")
    whitened_y, whitened_h = np.linalg.solve(np.linalg.cholesky(cov), np.column_stack((y, h))).T
    information = float(whitened_h @ whitened_h)
    if information == 0:
        return None
    e = float(whitened_h @ whitened_y) / information
    residual = whitened_y - whitened_h * e
    return EnergyFit(e, information ** -0.5, float(residual @ residual), len(y) - 1)
