#!/usr/bin/env python3
"""Asimov fit for B+ -> l nu gamma including high-stat pi0/eta templates.

This is a binned Poisson/Fisher fit in the native 14x9 corrected-mass x BDT
bins, per selected lepton flavour and pass/neutral-tag region.  Zbb background
shapes and finite-MC counts come from the full 4360-file central sample.
pi0/eta shapes and yields come from the 50k forced samples and carry Gaussian
normalisation constraints.  D0/D*0 are reported separately; their yield is not
inserted with an invented shape.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

FLAVOURS = ('e', 'mu')
REGIONS = ('pass', 'neutral_tag')
BACKGROUND = ('same_B_neutral', 'fragmentation', 'other_central')
COMPONENT = dict(same_B_pi0=0, same_B_eta_other_neutral=0, b_jet_fragmentation=1, other_central=2)
EXCLUSIVE = ('pi0', 'eta', 'D0')


def load(signal_path, central_path, exclusive_path):
    s = json.loads(signal_path.read_text())
    c = json.loads(central_path.read_text())
    e = json.loads(exclusive_path.read_text())
    st = s['signal_templates']
    mass_edges, score_edges = st['mass_edges_gev'], st['score_edges']
    nm, ns = len(mass_edges) - 1, len(score_edges) - 1
    sig = np.zeros((2, 2, nm, ns, 2))
    for x in st['components']:
        g, r, v = FLAVOURS.index(x['generated_flavour']), FLAVOURS.index(x['selected_flavour']), REGIONS.index(x['region'])
        sig[r, v, :, :, g] += np.asarray(x['expected'], float)
    counts = np.zeros((2, 2, nm, ns, 6), dtype=np.int64)
    for ch, region, component, m, b, n in c['fit_counts']:
        r, v = FLAVOURS.index(ch), REGIONS.index(region)
        counts[r, v, m, b, 3 * r + COMPONENT[component]] += n
    if counts.sum() != c['top_candidates']:
        raise ValueError('central counts do not close')
    ex = np.zeros((2, 2, nm, ns, 6), float)
    for i, mode in enumerate(('bplus2pi0lnu', 'bplus2etalnu', 'bplus2d0lnu')):
        for fl in FLAVOURS:
            fi = FLAVOURS.index(fl)
            for ri, region in enumerate(REGIONS):
                ex[fi, ri, :, :, 3 * fi + i] = np.asarray(
                    e['samples'][mode]['templates'][fl][region]['expected'], float)
    weight = s['zbb_exposure'] / c['processed']
    cent_y = counts * weight
    return s, c, e, sig, counts, cent_y, ex, mass_edges, score_edges, weight


def deviance(prediction, observed):
    z = (prediction - observed) / observed
    small = np.abs(z) < 1e-4
    u = z[small]
    return float(np.dot(observed[small], u*u*(.5-u/3.+u*u/4.)) + np.dot(observed[~small], z[~small]-np.log1p(z[~small])))


def numerical_injection(sig, cent_y, ex, counts, sigma):
    """Check the fixed-MC likelihood with a non-unity injected Asimov point."""
    mask = counts.sum(axis=-1) > 0
    sig = sig[mask].reshape(-1, 2)
    cent = cent_y[mask].reshape(-1, 6)
    ex = ex[mask].reshape(-1, 6)
    design = np.column_stack((sig, cent, ex))
    truth = np.asarray([1.4, .65, .92, 1.08, 1.03, 1.05, .95, .97, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    data = design @ truth
    n0 = 8
    def objective(theta):
        prediction = design @ theta
        g = 1. - data / prediction
        penalty = (theta[n0:] - 1.) / np.asarray(sigma)**2
        return (deviance(prediction, data) + .5 * np.dot((theta[n0:]-1.)**2, 1./np.asarray(sigma)**2),
                np.r_[design.T @ g, penalty])
    fit = minimize(objective, truth + .02, jac=True, method='L-BFGS-B', bounds=[(0., None)]*len(truth),
                   options=dict(maxiter=2000, ftol=1e-13, gtol=1e-8))
    if not fit.success:
        raise ValueError(f'numerical injection fit failed: {fit.message}')
    return dict(injected=truth.tolist(), fitted=fit.x.tolist(), nll=float(fit.fun),
                max_abs_deviation=float(np.max(np.abs(fit.x-truth))))


def fisher(sig, cent_y, ex, counts, include_exclusive, finite_mc, sigma):
    mask = counts.sum(axis=-1) > 0
    sig = sig[mask].reshape(-1, 2)
    cent_y = cent_y[mask].reshape(-1, 6)
    ex = ex[mask].reshape(-1, 6)
    counts = counts[mask].sum(axis=-1)
    bcent = cent_y @ np.ones(6)
    bex = ex @ np.ones(6)
    data = sig @ np.ones(2) + bcent + (bex if include_exclusive else 0.)
    cols = [sig, cent_y] + ([ex] if include_exclusive else [])
    design = np.column_stack(cols)
    variance = data + (bcent * bcent / counts if finite_mc else 0.)
    info = (design.T / variance) @ design
    if include_exclusive:
        n0 = 2 + 6
        for i, s in enumerate(sigma):
            info[n0 + i, n0 + i] += 1. / (s * s)
    cov = np.linalg.inv(info)
    return dict(sigma_mu=np.sqrt(np.diag(cov)[:2]).tolist(), covariance=cov.tolist(),
                bins=int(mask.sum()), signal_yield=float(sig.sum()),
                central_yield=float(bcent.sum()), exclusive_yield=float(bex.sum()),
                data_yield=float(data.sum()))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--signal', type=Path, default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json'))
    p.add_argument('--central', type=Path, default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/central.json'))
    p.add_argument('--exclusive', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_highstat_templates_20261213.json'))
    p.add_argument('--exclusive-summary', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_highstat_20261213.json'))
    p.add_argument('--out', type=Path, default=Path('docs/data/bplus_lnugamma_combined_fit_20261213.json'))
    a = p.parse_args()
    s, c, e, sig, counts, cent_y, ex, mass_edges, score_edges, weight = load(a.signal, a.central, a.exclusive)
    # Conservative normalisation constraints on the high-stat pi0/eta yields.
    sigma = [0.10, 0.15, 0.50, 0.10, 0.15, 0.50]
    out = dict(
        signal_input=str(a.signal), central_input=str(a.central), exclusive_input=str(a.exclusive),
        mass_edges_gev=mass_edges, score_edges=score_edges, bdt_threshold=s['signal_templates']['bdt_threshold'],
        bins_native=[len(mass_edges) - 1, len(score_edges) - 1],
        zbb_weight=weight, central_processed=c['processed'], central_top_candidates=c['top_candidates'],
        exclusive_constraints=dict(zip(('pi0_e', 'eta_e', 'D0_e', 'pi0_mu', 'eta_mu', 'D0_mu'), sigma)),
        note='Asimov Fisher fit, native 14x9 bins. Zbb uses full central counts; pi0/eta use 50k forced shapes and Gaussian normalisation constraints. D0 uses its measured 100k shape with a 50% normalisation constraint; D*0 (at most one tight event) is not in the fit.',
        no_exclusive=dict(fixed_mc=fisher(sig, cent_y, ex, counts, False, False, sigma),
                          finite_zbb_mc=fisher(sig, cent_y, ex, counts, False, True, sigma)),
        with_exclusive=dict(fixed_mc=fisher(sig, cent_y, ex, counts, True, False, sigma),
                            finite_zbb_mc=fisher(sig, cent_y, ex, counts, True, True, sigma)),
        numerical_injection=numerical_injection(sig, cent_y, ex, counts, sigma),
        exclusive_yields={k: dict(tight_counts=v['tight_counts'], expected=v['expected_yield'], upper95=v['upper95'])
                          for k, v in json.loads(a.exclusive_summary.read_text())['samples'].items()},
    )
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: {kk: v[kk]['sigma_mu'] for kk in ('fixed_mc', 'finite_zbb_mc')} for k, v in out.items() if k in ('no_exclusive', 'with_exclusive')}, indent=2))


if __name__ == '__main__':
    main()
