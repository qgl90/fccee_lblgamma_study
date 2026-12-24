import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_binning_stability import (fit_fraction_binned, fit_fraction_unbinned,
                                    hist2d_density, split_by_component,
                                    standardize)


def toy(n=1200, seed=7):
    rng = np.random.default_rng(seed)
    ns = n // 2
    sig = np.column_stack((rng.normal(.6, .28, ns), rng.uniform(.92, 1., ns)))
    bkg = np.column_stack((rng.normal(0., .55, n - ns), rng.uniform(.90, .99, n - ns)))
    mass = np.r_[sig[:, 0], bkg[:, 0]]
    score = np.r_[sig[:, 1], bkg[:, 1]]
    signal = np.r_[np.ones(ns, bool), np.zeros(n - ns, bool)]
    d = dict(mass=mass, score=score, signal=signal,
             channel=np.full(n, 'e'), region=np.full(n, 'pass'))
    return d


def test_density_is_normalized():
    x = np.column_stack((np.linspace(0, 2, 100), np.linspace(.9, 1, 100)))
    h = hist2d_density(x, (np.linspace(0, 2, 5), np.linspace(.9, 1, 4)))
    assert np.isclose(h.sum(), 1.)
    assert np.all(h >= 0.)


def test_split_is_deterministic_and_partitions():
    d = toy()
    a, b = split_by_component(d, seed=11)
    a2, b2 = split_by_component(d, seed=11)
    assert set(a['signal']) == {False, True}
    assert set(b['signal']) == {False, True}
    assert len(a['mass']) + len(b['mass']) == len(d['mass'])
    assert np.array_equal(a['mass'], a2['mass'])
    assert np.array_equal(b['mass'], b2['mass'])


def test_binned_fit_recovers_a_known_fraction():
    d = toy(seed=13)
    a, b = split_by_component(d, seed=13)
    z_a, z_b, _, _ = standardize(a, b)
    edges = (np.linspace(-4.0, 4.0, 4), np.linspace(-2.5, 2.5, 3))
    f_true = b['signal'].mean()
    r = fit_fraction_binned(z_a[a['signal']], z_a[~a['signal']], z_b, edges)
    assert abs(r['fraction'] - f_true) < .2
    assert np.isfinite(r['sigma']) and r['sigma'] > 0


def test_unbinned_fit_recovers_a_known_fraction():
    d = toy(seed=17)
    a, b = split_by_component(d, seed=17)
    z_a, z_b, _, _ = standardize(a, b)
    f_true = b['signal'].mean()
    r = fit_fraction_unbinned(z_a[a['signal']], z_a[~a['signal']], z_b)
    assert abs(r['fraction'] - f_true) < .25
    assert np.isfinite(r['sigma']) and r['sigma'] > 0
