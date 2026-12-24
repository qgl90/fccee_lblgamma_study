#!/usr/bin/env python3
"""Generate a representative toy dataset and fit the frozen charged-channel model.

The fit uses the native 14x9 corrected-mass x BDT bins, both lepton
flavours, the veto-pass and neutral-tag regions, and the same 14 parameters as
``fit_charged_with_exclusive.py``: two signal strengths, six Zbb background
scales and six constrained exclusive-background scales.  The toy is a Poisson
draw from the frozen expected yields; it is a closure/sensitivity illustration,
not an observed dataset.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from fit_charged_with_exclusive import (BACKGROUND, FLAVOURS, REGIONS, load,
                                        deviance)

MASS_LABELS = ('0-2', '2-3', '3-3.5', '3.5-4', '4-4.5', '4.5-4.8', '4.8-5',
               '5-5.279', '5.279-5.6', '5.6-6', '6-7', '7-9', '9-15', '>=15')
SIGNAL_SCALE = 20.
SCORE_LABELS = ('0-0.5', '0.5-0.9', '0.9-0.97', '0.97-thr', 'thr-0.988',
                '0.988-0.9885', '0.9885-0.9887', '0.9887-0.99', '0.99-1')


def design_arrays(sig, cent_y, ex, counts):
    mask = counts.sum(axis=-1) > 0
    return (mask, sig[mask].reshape(-1, 2), cent_y[mask].reshape(-1, 6),
            ex[mask].reshape(-1, 6), counts[mask].sum(axis=-1))


def make_design(sig, cent_y, ex, counts):
    mask, s, c, x, n = design_arrays(sig, cent_y, ex, counts)
    design = np.column_stack((s, c, x))
    return mask, design, n


def fit_data(design, data, sigma, centre=1.):
    """Exact fit: the likelihood is convex and smooth, so Newton steps with analytic derivatives reach the minimum.

    MINUIT on the scaled likelihood (used until 2026-12-24) stopped early, because its tolerance was scaled too.
    Errors are from the inverse second-derivative matrix of -ln L.
    """
    n0 = 8
    pull = np.r_[np.zeros(n0), 1. / np.asarray(sigma, float) ** 2]
    centre = np.r_[np.ones(n0), np.broadcast_to(centre, len(sigma))]
    theta = np.ones(design.shape[1])
    for _ in range(50):
        prediction = design @ theta
        if np.any(prediction <= 0):
            raise RuntimeError('fit left the region of positive expected counts')
        gradient = design.T @ (1. - data / prediction) + pull * (theta - centre)
        hessian = (design.T * (data / prediction ** 2)) @ design + np.diag(pull)
        step = np.linalg.solve(hessian, gradient)
        theta = theta - step
        if np.max(np.abs(step)) < 1e-10:
            break
    else:
        raise RuntimeError('fit did not converge')
    nll = deviance(design @ theta, data) + .5 * np.dot(pull, (theta - centre) ** 2)
    return theta, np.sqrt(np.diag(np.linalg.inv(hessian))), nll


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--signal', type=Path,
                   default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json'))
    p.add_argument('--central', type=Path,
                   default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/central.json'))
    p.add_argument('--exclusive', type=Path,
                   default=Path('docs/data/bplus_lnugamma_exclusive_highstat_templates_20261224.json'))
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--figure', type=Path, required=True)
    p.add_argument('--toys', type=int, default=100)
    p.add_argument('--seed', type=int, default=20261213)
    a = p.parse_args()
    s, c, e, sig, counts, cent_y, ex, mass_edges, score_edges, weight = load(
        a.signal, a.central, a.exclusive)
    sigma = [0.10, 0.15, 0.50, 0.10, 0.15, 0.50]
    mask, design, n = make_design(sig, cent_y, ex, counts)
    truth = np.ones(14)
    expected = design @ truth
    rng = np.random.default_rng(a.seed)
    data = rng.poisson(expected).astype(float)
    fitted, errors, nll = fit_data(design, data, sigma)
    expected_sig = np.array([sig[ch].sum() for ch in range(2)])
    expected_bkg = np.array([(cent_y[ch].sum() + ex[ch].sum()) for ch in range(2)])
    fitted_sig = expected_sig * fitted[:2]
    # Toy ensemble for pull distributions.
    pulls = []
    for _ in range(a.toys):
        d = rng.poisson(expected).astype(float)
        # the external measurements behind the constraints fluctuate as well
        centre = rng.normal(1., sigma)
        x, err, _ = fit_data(design, d, sigma, centre=centre)
        pulls.append((x[:2] - 1.) / err[:2])
    pulls = np.asarray(pulls)
    # Mass projection at the frozen tight BDT threshold.
    threshold = s['signal_templates']['bdt_threshold']
    low = next(i for i, x in enumerate(score_edges[:-1]) if x >= threshold)
    high = len(score_edges) - 1
    nm = len(mass_edges) - 1
    def project(arr, flav, region):
        return arr[flav, region, :, low:high].sum(axis=(1, 2))
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5), layout='constrained',
                             gridspec_kw=dict(width_ratios=(1.6, 1), height_ratios=(1, 1)))
    # Show the signal peak region; the full 0-15 GeV projection hides the
    # sub-percent signal under the Zbb background. The signal is scaled by 20.
    mass_lo, mass_hi = 2, 10
    x_all = np.arange(nm)
    x = x_all[mass_lo:mass_hi]
    full_data = np.zeros_like(counts, dtype=float)
    full_data[mask, 0] = data
    for ch, (name, ax) in enumerate(zip(('Electron', 'Muon'), axes[0])):
        b = (project(cent_y, ch, 0) + project(ex, ch, 0))[mass_lo:mass_hi]
        sg = sig[ch, 0, :, low:high, :].sum(axis=(1, 2))[mass_lo:mass_hi]
        bdata = full_data[ch, 0, :, low:high].sum(axis=(1, 2))[mass_lo:mass_hi]
        ax.bar(x, b, color='#8aa0b8', label='Zbb + exclusive background')
        ax.step(x, sg * SIGNAL_SCALE, where='mid', color='#d55e00', lw=2,
                label=f'Signal x{SIGNAL_SCALE}')
        ax.errorbar(x, bdata, yerr=np.sqrt(np.maximum(bdata, 1)), fmt='ko', ms=3,
                    lw=0, label='toy Poisson data')
        ax.set(yscale='log', xticks=x, xticklabels=[MASS_LABELS[i] for i in x],
               xlabel='Corrected mass [GeV]', ylabel=f'{name}: events / bin')
        ax.tick_params(axis='x', rotation=45, labelsize=7)
        ax.grid(axis='y', alpha=.25)
        ax.set_title(f'{name}: BDT >= {threshold:.6f}; fit strength {fitted[ch]:.3f} +/- {errors[ch]:.3f}', fontsize=9)
    axes[0,0].legend(fontsize=7, loc='upper right')
    # Pull distributions.
    for ch, (name, ax) in enumerate(zip(('Electron', 'Muon'), axes[1])):
        ax.hist(pulls[:, ch], bins=np.linspace(-5, 5, 41), color='#4c72b0', alpha=.8)
        ax.axvline(0, color='k', lw=1)
        ax.set(xlabel=f'({name} fitted strength - 1) / fit error', ylabel='toys', title=f'{name}: {a.toys} Poisson toys; pull width {pulls[:,ch].std(ddof=1):.2f}')
        ax.grid(alpha=.2)
    fig.suptitle(f'Frozen B+ -> l+ nu gamma toy fit (signal x{SIGNAL_SCALE} in mass panels)', fontsize=11)
    fig.savefig(a.figure, dpi=160)
    plt.close(fig)
    out = dict(
        seed=a.seed, toys=a.toys, bins=int(mask.sum()), bdt_threshold=threshold,
        expected_signal_yield=dict(e=float(expected_sig[0]), mu=float(expected_sig[1])),
        expected_background_yield=dict(e=float(expected_bkg[0]), mu=float(expected_bkg[1])),
        representative_toy=dict(
            signal_strength=dict(e=float(fitted[0]), mu=float(fitted[1])),
            signal_strength_error=dict(e=float(errors[0]), mu=float(errors[1])),
            signal_yield=dict(e=float(fitted_sig[0]), mu=float(fitted_sig[1])),
            expected_signal_yield=dict(e=float(expected_sig[0]), mu=float(expected_sig[1])),
            nll=nll,
        ),
        pull=dict(
            e_mean=float(pulls[:,0].mean()), e_std=float(pulls[:,0].std(ddof=1)),
            mu_mean=float(pulls[:,1].mean()), mu_std=float(pulls[:,1].std(ddof=1)),
        ),
        toy_counts=data.astype(int).tolist(),
        note=('Poisson toy from the frozen expected yields; all 14 parameters fitted. '
              'The constraint centres fluctuate in the toys; errors are from the second derivatives of -ln L. This is a closure '
              'illustration, not an observed result.'),
    )
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.figure.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
