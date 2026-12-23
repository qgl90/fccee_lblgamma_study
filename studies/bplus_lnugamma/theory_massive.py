"""Finite-lepton-mass radiative pseudoscalar Dalitz density, in GeV.

Kernels and pointlike normalization: arXiv:2012.02120v2, Eqs. (1)–(12)
and (27)–(31). B form factors use the folded axial convention of
arXiv:1110.3228 Eq. (2.10), after the pointlike Ward term is moved into the
helicity-suppressed bremsstrahlung amplitude. Do not add another contact term.
This is the single-real-photon rate, not virtual/multiphoton QED corrections.
"""

import math

import numpy as np
from scipy.integrate import quad_vec

from theory import HBAR_GEV_S, form_factors


def _mass_ratio(mass_lepton, mass_parent):
    if not 0 <= mass_lepton < mass_parent:
        raise ValueError('required 0 <= lepton mass < parent mass')
    return (mass_lepton/mass_parent)**2


def lepton_energy_bounds(eg, mass_lepton, mass_parent):
    """Exact charged-lepton limits in the parent rest frame."""
    x = 2*np.asarray(eg)/mass_parent
    r = _mass_ratio(mass_lepton, mass_parent)
    q = 1-x
    return (mass_parent/2*(q + r/q), mass_parent/2*(1+r))


def _components(inputs, r, fv, fa, pt, sd_plus, sd_minus, int_plus, int_minus):
    # Common prefactor after cancelling r and (1-r)^2 against the two-body
    # width. F^± are dimensionless; no 1/r expression at the massless limit.
    m = inputs.m_B
    c = inputs.alpha_em * inputs.G_F**2 * inputs.V_ub**2 * m**5/(64*math.pi**2)
    f = inputs.f_B/m
    return np.array([c * 4*r*f*f * pt,
                     c * ((fv+fa)**2*sd_plus + (fv-fa)**2*sd_minus),
                     -c * 4*r*f * ((fv+fa)*int_plus + (fv-fa)*int_minus)])


def dalitz_components(eg, el, mass_lepton, *, inputs, **form_factor_options):
    """Pointlike, structure-dependent, and interference d²Γ/dEg dEl."""
    m = inputs.m_B
    r = _mass_ratio(mass_lepton, m)
    eg, el = np.broadcast_arrays(np.asarray(eg, dtype=float), np.asarray(el, dtype=float))
    x = 2*eg/m
    y = 2*el/m-r
    keep = (x > 0) & (x < 1-r)
    low = 1-x + np.divide(x*r, 1-x, where=keep, out=np.zeros_like(x))
    keep = keep & (y >= low-2e-13) & (y <= 1+2e-13)
    result = np.zeros((3, *eg.shape))
    if not np.any(keep):
        return result
    xv = x[keep]
    q = 1-xv
    z = np.clip(xv+y[keep]-1, xv*r/q, xv)
    w = xv-z
    a = z*q-r*xv
    sd_plus = z*a
    sd_minus = w*(w*q+r*xv)
    if r:
        wz = w/z
        pt = wz*(1 + 2*(1-r)*(q-xv*r/z)/xv**2)
        int_plus = -wz*a/xv
        int_minus = wz*(xv+a/xv)
    else:
        pt = int_plus = int_minus = np.zeros_like(z)
    fv, fa = form_factors(eg[keep], inputs, **form_factor_options)
    result[:, keep] = (2/m)**2*_components(inputs, r, fv, fa, pt, sd_plus, sd_minus, int_plus, int_minus)
    return result


def photon_components(eg, mass_lepton, *, inputs, **form_factor_options):
    """Closed lepton-energy integral of the three components, dΓ/dEg."""
    m = inputs.m_B
    r = _mass_ratio(mass_lepton, m)
    x = 2*np.asarray(eg, dtype=float)/m
    keep = (x > 0) & (x < 1-r)
    result = np.zeros((3, *x.shape))
    if not np.any(keep):
        return result
    xv = x[keep]
    q = 1-xv
    gap = q-r
    sd = xv**3*(2*q+r)*(gap/q)**2/6
    if r:
        log = np.log1p(gap/r)
        pt = ((2*(1-r)*(q+r)+xv**2)*log-((2-xv)**2/q-4*r)*gap)/xv
        int_plus = xv/2*(-gap*(1+r/q)+2*r*log)
        int_minus = -int_plus + xv**2*(-gap/q + log)
    else:
        pt = int_plus = int_minus = np.zeros_like(xv)
    fv, fa = form_factors(xv*m/2, inputs, **form_factor_options)
    result[:, keep] = 2/m*_components(inputs, r, fv, fa, pt, sd, sd, int_plus, int_minus)
    return result


def partial_br_components(e_min, mass_lepton, *, inputs, **form_factor_options):
    """Integrate with a nonzero explicit hard-photon threshold, up to the massive endpoint."""
    upper = inputs.m_B/2*(1-_mass_ratio(mass_lepton, inputs.m_B))
    if not 0 < e_min < upper:
        raise ValueError('hard-photon threshold outside physical support')
    return quad_vec(lambda e: photon_components(e, mass_lepton, inputs=inputs, **form_factor_options),
                    e_min, upper, epsabs=1e-24, epsrel=1e-8)[0]*inputs.tau_B/HBAR_GEV_S
