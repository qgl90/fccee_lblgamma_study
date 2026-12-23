#!/usr/bin/env python3
"""Binning stability and unbinned cross-check for the reduced charged sample.

The reduced candidate table is split once by component into a template half and
an independent pseudo-data half.  Binned two-dimensional Poisson fits are run
over several mass x BDT bin granularities; the same pseudo-data are fitted with
an unbinned two-dimensional KDE likelihood.  This validates the estimator and
the binning approximation on the available reduced sample.  It is not a
physical-background normalisation and it is not a data measurement.
"""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import gaussian_kde

MASS_MIN = 3.0
MASS_MAX = 7.0
SCORE_MIN = 0.9
NATIVE_MASS = np.array([0., 2., 3., 3.5, 4., 4.5, 4.8, 5., 5.27934,
                        5.6, 6., 7., 9., 15., np.inf])
NATIVE_SCORE = np.array([0., .5, .9, .97, .9869818091392517, .988,
                         .9885, .9887, .99, 1.])


def load_reduced(path, mass_min=MASS_MIN, mass_max=MASS_MAX, score_min=SCORE_MIN):
    masses, scores, signal, channels, regions = [], [], [], [], []
    with Path(path).open() as stream:
        for row in csv.DictReader(stream):
            component = row['component']
            if component not in ('central', 'signal_fiducial_direct'):
                continue
            try:
                m = float(row['m_corr'])
                s = float(row['bdt_score'])
                veto = int(float(row['pass_neutral_veto_500']))
            except (TypeError, ValueError):
                continue
            if not (np.isfinite(m) and np.isfinite(s)):
                continue
            if not (mass_min <= m <= mass_max and s >= score_min):
                continue
            masses.append(m)
            scores.append(s)
            signal.append(component == 'signal_fiducial_direct')
            channels.append(row['channel'])
            regions.append('pass' if veto else 'neutral_tag')
    if not masses:
        raise ValueError('no reduced candidates survive the selection')
    return dict(mass=np.asarray(masses), score=np.asarray(scores),
                signal=np.asarray(signal, dtype=bool),
                channel=np.asarray(channels), region=np.asarray(regions))


def split_by_component(data, seed=20261213):
    """Stratified deterministic half-split: A templates, B pseudo-data."""
    rng = np.random.default_rng(seed)
    a, b = [], []
    for state in (False, True):
        idx = np.flatnonzero(data['signal'] == state)
        perm = rng.permutation(idx)
        half = len(perm) // 2
        a.extend(perm[:half].tolist())
        b.extend(perm[half:].tolist())
    a, b = np.asarray(a, int), np.asarray(b, int)
    subset = lambda i: {k: v[i] for k, v in data.items()}
    return subset(a), subset(b)


def standardize(template, target):
    center = np.column_stack((template['mass'], template['score'])).mean(axis=0)
    scale = np.column_stack((template['mass'], template['score'])).std(axis=0)
    if np.any(scale <= 0):
        raise ValueError('degenerate reduced-sample observable')
    tf = lambda d: (np.column_stack((d['mass'], d['score'])) - center) / scale
    return tf(template), tf(target), center, scale


class Density:
    def __init__(self, x, bandwidth_multiplier=None):
        if len(x) < 3:
            raise ValueError('too few events for KDE')
        self.kde = gaussian_kde(x.T)
        if bandwidth_multiplier is not None:
            if bandwidth_multiplier <= 0:
                raise ValueError('KDE bandwidth multiplier must be positive')
            # SciPy's scalar bw_method is an absolute factor, not a multiplier
            # of Scott's rule.  Scale the actual Scott factor explicitly.
            self.kde.set_bandwidth(bw_method=self.kde.factor * bandwidth_multiplier)

    def pdf(self, x):
        return np.clip(self.kde(x.T), 1e-300, None)


def hist2d_density(x, edges):
    counts, _, _ = np.histogram2d(x[:, 0], x[:, 1], bins=edges)
    if counts.sum() == 0:
        raise ValueError('empty template')
    return counts / counts.sum()


def hist2d_counts(x, edges):
    return np.histogram2d(x[:, 0], x[:, 1], bins=edges)[0]


def fit_fraction_binned(a_signal, a_background, b_all, edges):
    """Fit the signal fraction with a binned Poisson likelihood."""
    s = hist2d_density(a_signal, edges).ravel()
    b = hist2d_density(a_background, edges).ravel()
    n = hist2d_counts(b_all, edges).ravel()
    total = n.sum()
    if total == 0:
        raise ValueError('empty pseudo-data')
    if np.any((s + b == 0) & (n > 0)):
        raise ValueError('pseudo-data populate a bin with zero template support')
    if n.sum() != len(b_all):
        raise ValueError('bin edges did not contain every pseudo-data event')

    def nll(fraction):
        mu = total * ((1. - fraction) * b + fraction * s)
        keep = n > 0
        return 2. * np.sum(mu[keep] - n[keep] + n[keep] * np.log(n[keep] / mu[keep]))

    fit = minimize_scalar(nll, bounds=(1e-6, 1. - 1e-6), method='bounded',
                          options=dict(xatol=1e-10))
    if not fit.success:
        raise ValueError(f'binned fit failed: {fit.message}')
    mu = total * ((1. - fit.x) * b + fit.x * s)
    keep = mu > 0
    info = total * total * np.sum((s[keep] - b[keep]) ** 2 / mu[keep])
    sigma = 1. / np.sqrt(info) if info > 0 else np.inf
    return dict(fraction=float(fit.x), sigma=float(sigma),
                nll=float(fit.fun), bins=int(len(s)),
                total_pseudo_data=int(total))


def fit_fraction_unbinned(a_signal, a_background, b_all, bandwidth_multiplier=None):
    """Fit the signal fraction with an unbinned two-dimensional KDE likelihood."""
    s = Density(a_signal, bandwidth_multiplier)
    b = Density(a_background, bandwidth_multiplier)
    x = b_all
    sp, bp = s.pdf(x), b.pdf(x)

    def nll(fraction):
        p = (1. - fraction) * bp + fraction * sp
        return -float(np.sum(np.log(np.clip(p, 1e-300, None))))

    fit = minimize_scalar(nll, bounds=(1e-6, 1. - 1e-6), method='bounded',
                          options=dict(xatol=1e-10))
    if not fit.success:
        raise ValueError(f'unbinned fit failed: {fit.message}')
    fraction = float(fit.x)
    # Fisher information on a regular grid in the standardized coordinates.
    lo = np.min(np.vstack((a_signal, a_background)), axis=0)
    hi = np.max(np.vstack((a_signal, a_background)), axis=0)
    gx = np.linspace(lo[0], hi[0], 180)
    gy = np.linspace(lo[1], hi[1], 180)
    xx, yy = np.meshgrid(gx, gy)
    grid = np.column_stack((xx.ravel(), yy.ravel()))
    sg, bg = s.pdf(grid), b.pdf(grid)
    p = (1. - fraction) * bg + fraction * sg
    keep = p > 0
    area = (gx[1] - gx[0]) * (gy[1] - gy[0])
    info = len(x) * np.sum((sg[keep] - bg[keep]) ** 2 / p[keep]) * area
    sigma = 1. / np.sqrt(info) if info > 0 else np.inf
    return dict(fraction=fraction, sigma=float(sigma),
                nll=float(fit.fun), events=int(len(x)),
                bandwidth='scott' if bandwidth_multiplier is None else f'scott x {bandwidth_multiplier}')


def quantile_edges(values, count):
    edges = np.unique(np.quantile(values, np.linspace(0., 1., count + 1)))
    if len(edges) < 2:
        raise ValueError('cannot construct non-empty quantile bins')
    return edges


def schemes(a, b):
    # Quantile bins use the union only to make the diagnostic bins cover
    # every pseudo-data event; template shapes still come from half A.
    mass = np.r_[a['mass'], b['mass']]
    score = np.r_[a['score'], b['score']]
    out = [
        ('native_frozen', NATIVE_MASS, NATIVE_SCORE),
        ('mass4_score2', quantile_edges(mass, 4), quantile_edges(score, 2)),
        ('mass6_score3', quantile_edges(mass, 6), quantile_edges(score, 3)),
        ('mass8_score4', quantile_edges(mass, 8), quantile_edges(score, 4)),
        ('mass10_score3', quantile_edges(mass, 10), quantile_edges(score, 3)),
        ('mass10_score5', quantile_edges(mass, 10), quantile_edges(score, 5)),
        ('mass14_score5', quantile_edges(mass, 14), quantile_edges(score, 5)),
        ('mass14_score9', quantile_edges(mass, 14), quantile_edges(score, 9)),
        ('mass20_score9', quantile_edges(mass, 20), quantile_edges(score, 9)),
    ]
    return out


def make_comparison(stability, unbinned, f_true):
    valid = [x for x in stability if x.get('status') == 'ok']
    if not valid:
        raise ValueError('no supported binning schemes')
    # The finest supported 2D scheme is the closest reduced-sample analogue of
    # the frozen native fit; native itself is too sparse after the half split.
    finest = max(valid, key=lambda x: (x['bins'], x['mass_bins']))
    coarse = min(valid, key=lambda x: x['bins'])
    return dict(
        supported_schemes=len(valid), unsupported_schemes=len(stability) - len(valid),
        unsupported=[dict(scheme=x['scheme'], reason=x.get('reason', 'unknown'))
                     for x in stability if x.get('status') != 'ok'],
        binned_finest=finest, binned_coarsest=coarse,
        reference_scheme=finest['scheme'],
        binned_max_sigma=max(valid, key=lambda x: x['sigma']),
        binned_min_sigma=min(valid, key=lambda x: x['sigma']),
        fraction_spread=float(max(x['fraction'] for x in valid)
                              - min(x['fraction'] for x in valid)),
        unbinned_minus_finest_fraction=float(unbinned['fraction'] - finest['fraction']),
        unbinned_fraction=float(unbinned['fraction']),
        unbinned_sigma=float(unbinned['sigma']),
        finest_bias=float(finest['fraction'] - f_true),
        unbinned_bias=float(unbinned['fraction'] - f_true),
    )


def run(path, out_path, figure_path, seed=20261213, mass_min=MASS_MIN,
        mass_max=MASS_MAX, score_min=SCORE_MIN):
    data = load_reduced(path, mass_min, mass_max, score_min)
    a, b = split_by_component(data, seed)
    z_a, z_b, center, scale = standardize(a, b)
    a_signal = z_a[a['signal']]
    a_background = z_a[~a['signal']]
    b_signal = z_b[b['signal']]
    b_all = z_b
    f_true = len(b_signal) / len(b_all)
    if len(a_signal) < 3 or len(a_background) < 3 or len(b_signal) < 3:
        raise ValueError('reduced split has insufficient signal or background')

    stability = []
    for name, mass_edges, score_edges in schemes(a, b):
        # Raw coordinates for the binned fit; KDE uses standardized coordinates.
        raw_b = np.column_stack((b['mass'], b['score']))
        def get(d, mask):
            return np.column_stack((d['mass'][mask], d['score'][mask]))
        try:
            result = fit_fraction_binned(get(a, a['signal']), get(a, ~a['signal']),
                                        raw_b, (mass_edges, score_edges))
        except ValueError as exc:
            stability.append(dict(scheme=name, status='unsupported',
                                  reason=str(exc),
                                  mass_bins=int(len(mass_edges) - 1),
                                  score_bins=int(len(score_edges) - 1)))
            continue
        result.update(status='ok', scheme=name,
                      mass_bins=int(len(mass_edges) - 1),
                      score_bins=int(len(score_edges) - 1),
                      bias=float(result['fraction'] - f_true),
                      pull=float((result['fraction'] - f_true) / result['sigma'])
                      if np.isfinite(result['sigma']) and result['sigma'] > 0 else None,
                      mass_edges=[float(x) for x in mass_edges],
                      score_edges=[float(x) for x in score_edges])
        stability.append(result)

    # Explicit negative control: a mass-only 2D projection with one score bin.
    mass_only_score = np.array([np.min(b['score']) - 1e-6, np.max(b['score']) + 1e-6])
    mass_only_edges = quantile_edges(np.r_[a['mass'], b['mass']], 6)
    mass_only = fit_fraction_binned(
        np.column_stack((a['mass'][a['signal']], a['score'][a['signal']])),
        np.column_stack((a['mass'][~a['signal']], a['score'][~a['signal']])),
        np.column_stack((b['mass'], b['score'])),
        (mass_only_edges, mass_only_score))
    mass_only.update(scheme='mass6_only', bias=mass_only['fraction'] - f_true,
                     pull=(mass_only['fraction'] - f_true) / mass_only['sigma'])

    unbinned = fit_fraction_unbinned(a_signal, a_background, b_all)
    unbinned.update(status='ok', bias=unbinned['fraction'] - f_true,
                    pull=(unbinned['fraction'] - f_true) / unbinned['sigma'])
    bandwidth = []
    for method in (None, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0):
        r = fit_fraction_unbinned(a_signal, a_background, b_all, method)
        bandwidth.append(dict(method='scott' if method is None else f'scott x {method}',
                              fraction=r['fraction'], bias=r['fraction'] - f_true))

    report = dict(
        input=str(path), selection=dict(mass_gev=[mass_min, mass_max],
                                         score_min=score_min,
                                         component='signal_fiducial_direct vs central'),
        counts=dict(all=int(len(data['mass'])), signal=int(data['signal'].sum()),
                    background=int((~data['signal']).sum()),
                    template_signal=int(len(a_signal)),
                    template_background=int(len(a_background)),
                    pseudo_signal=int(len(b_signal)),
                    pseudo_background=int((~b['signal']).sum()),
                    pseudo_total=int(len(b_all)), f_true=float(f_true)),
        split=dict(seed=seed, strategy='stratified half split by component',
                   template_standardization=dict(center=center.tolist(),
                                                  scale=scale.tolist())),
        binning_stability=stability,
        unbinned=unbinned,
        mass_only_diagnostic=mass_only,
        bandwidth_scan=bandwidth,
        comparison=make_comparison(stability, unbinned, f_true),

        note=('Reduced-sample estimator closure, not a physical background or data measurement. '
              'The half-split is independent by construction; KDE bandwidth and binning are varied. '
              'The selected reduced sample is high-purity and does not represent the frozen Zbb S/B. '
              'A mass-only projection was tested separately and is biased; the 2D BDT slice is required.'),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    plot(report, figure_path)
    print(json.dumps({k: report[k] for k in ('counts', 'comparison')}, indent=2))
    return report


def plot(report, path):
    valid = [x for x in report['binning_stability'] if x.get('status') == 'ok']
    bins = [x['bins'] for x in valid]
    frac = [x['fraction'] for x in valid]
    sigma = [x['sigma'] for x in valid]
    names = [x['scheme'] for x in valid]
    f_true = report['counts']['f_true']
    u = report['unbinned']

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), layout='constrained')
    ax = axes[0]
    ax.scatter(bins, np.asarray(frac) * 100., c='C0', label='binned')
    ax.axhline(f_true * 100., color='C2', linestyle='--', label='pseudo-data truth')
    ax.axhline(u['fraction'] * 100., color='C3', linestyle=':', label='unbinned KDE')
    for x, y, name in zip(bins, frac, names):
        ax.annotate(name.replace('_', ' '), (x, y * 100.), fontsize=6,
                    xytext=(3, 3), textcoords='offset points')
    ax.set(xscale='log', xlabel='number of 2D bins', ylabel='signal fraction [%]',
           title='Fit fraction versus binning')
    ax.legend(fontsize=7)

    ax = axes[1]
    ax.scatter(bins, np.asarray(sigma) * 100., c='C0', label='binned')
    ax.axhline(u['sigma'] * 100., color='C3', linestyle=':', label='unbinned KDE')
    ax.set(xscale='log', xlabel='number of 2D bins', ylabel='sigma(f) [%]',
           title='Expected precision versus binning')
    ax.legend(fontsize=7)
    fig.suptitle('Reduced-sample binning stability and unbinned cross-check')
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidates', type=Path,
                   default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/mass_template_pilot/candidate_templates.csv'))
    p.add_argument('--out', type=Path,
                   default=Path('docs/data/bplus_lnugamma_binning_unbinned_20261213.json'))
    p.add_argument('--figure', type=Path,
                   default=Path('docs/data/bplus_lnugamma_binning_unbinned_20261213.png'))
    p.add_argument('--seed', type=int, default=20261213)
    p.add_argument('--mass-min', type=float, default=MASS_MIN)
    p.add_argument('--mass-max', type=float, default=MASS_MAX)
    p.add_argument('--score-min', type=float, default=SCORE_MIN)
    a = p.parse_args()
    run(a.candidates, a.out, a.figure, a.seed, a.mass_min, a.mass_max, a.score_min)


if __name__ == '__main__':
    main()
