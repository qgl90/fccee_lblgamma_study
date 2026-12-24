import math

import numpy as np
import pytest
from scipy.integrate import quad_vec

from theory import PAPER_INPUTS as B, dalitz_density_e, differential_width_dE
from theory_massive import dalitz_components, lepton_energy_bounds, partial_br_components, photon_components


@pytest.mark.parametrize('ml', [0.00051099893, .10565837])
@pytest.mark.parametrize('eg', [1., 1.75, 2.635])
def test_published_photon_spectrum_integrates_all_three_dalitz_terms(ml, eg):
    x = 2*eg/B.m_B
    r = (ml/B.m_B)**2
    # Logarithmic coordinates independently resolve the collinear region.
    lo, hi = math.log(x*r/(1-x)), math.log(x)
    def integrand(t):
        z = math.exp(t)
        el = (1+r-x+z)*B.m_B/2
        return dalitz_components(eg, el, ml, inputs=B)*z*B.m_B/2
    numeric = quad_vec(integrand, lo, hi, epsabs=1e-25, epsrel=1e-9)[0]
    analytic = photon_components(eg, ml, inputs=B)
    np.testing.assert_allclose(numeric, analytic, atol=1e-23, rtol=1e-7)


def test_exact_massless_limit_without_singular_pointlike_normalization():
    eg = np.array([1., 1.4, 2., 2.4])
    el = np.array([2.1, 1.9, 2.2, 2.5])
    np.testing.assert_allclose(dalitz_components(eg, el, 0., inputs=B).sum(axis=0),
                               dalitz_density_e(eg, el, B), rtol=1e-13)
    np.testing.assert_allclose(photon_components(eg, 0., inputs=B).sum(axis=0),
                               differential_width_dE(eg, B), rtol=1e-13)


def test_support_and_collinear_limit_for_muons():
    ml = .10565837
    r = (ml/B.m_B)**2
    eg = 1.2
    lo, hi = lepton_energy_bounds(eg, ml, B.m_B)
    np.testing.assert_array_equal(dalitz_components(eg, [lo-1e-6, hi+1e-6], ml, inputs=B), np.zeros((3,2)))
    hard_endpoint = B.m_B/2*(1-r)
    assert not photon_components(hard_endpoint+1e-6, ml, inputs=B).any()
    with pytest.raises(ValueError, match='threshold'):
        partial_br_components(0., ml, inputs=B)
    with pytest.raises(ValueError, match='threshold'):
        partial_br_components(hard_endpoint+1e-6, ml, inputs=B)
    assert np.all(dalitz_components(eg, np.linspace(lo,hi,400), ml, inputs=B).sum(axis=0)>0)


def test_inner_bremsstrahlung_soft_limit_matches_the_universal_radiator():
    ml = .10565837
    r = (ml/B.m_B)**2
    tree_width = B.G_F**2*B.V_ub**2*B.f_B**2*B.m_B**3*r*(1-r)**2/(8*math.pi)
    expected = tree_width*B.alpha_em/math.pi*((1+r)/(1-r)*math.log(1/r)-2)
    eg = 1e-7
    assert eg*photon_components(eg, ml, inputs=B)[0] == pytest.approx(expected, rel=1e-6)
