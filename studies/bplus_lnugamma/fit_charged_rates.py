#!/usr/bin/env python3
"""Rate-only Asimov fit in mass, frozen BDT, lepton and neutral-tag categories."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

FLAVOURS = ('e', 'mu')
REGIONS = ('pass', 'neutral_tag')
BACKGROUND = ('same_B_neutral', 'fragmentation', 'other_central')
COMPONENT = dict(same_B_pi0=0, same_B_eta_other_neutral=0, b_jet_fragmentation=1, other_central=2)


def read_templates(signal, central):
    s = signal['signal_templates']
    if any(s[k] != central[k] for k in ('mass_edges_gev', 'score_edges')):
        raise ValueError('signal and central templates use different bins')
    mass = [0., 3., 4.8, 5.6, 'inf']
    score = [0., .9, .97, s['bdt_threshold'], 1.]
    im, ib = (np.searchsorted([edges.index(v) for v in coarse], np.arange(len(edges)-1), side='right')-1
              for edges, coarse in ((s['mass_edges_gev'], mass), (s['score_edges'], score)))
    shape = (2, 2, len(mass)-1, len(score)-1)
    sig = np.zeros((*shape, 2))
    bkg = np.zeros((*shape, 6), dtype=np.int64)
    all_bins = np.ix_(im, ib)
    for c in s['components']:
        g, r, v = FLAVOURS.index(c['generated_flavour']), FLAVOURS.index(c['selected_flavour']), REGIONS.index(c['region'])
        np.add.at(sig[r, v, :, :, g], all_bins, np.asarray(c['expected']))
    for ch, region, component, m, b, n in central['fit_counts']:
        r, v = FLAVOURS.index(ch), REGIONS.index(region)
        bkg[r, v, im[m], ib[b], 3*r+COMPONENT[component]] += n
    if bkg.sum() != central['top_candidates']:
        raise ValueError('rebinning did not preserve the inclusive candidate count')
    sig, bkg = sig.reshape(-1, 2), bkg.reshape(-1, 6)
    counts = bkg.sum(axis=1)
    if np.any((counts == 0) & (sig.sum(axis=1) > 0)):
        raise ValueError('no central MC support in a signal-populated bin; do not treat zero survivors as zero background')
    has_background = counts > 0
    weight = signal['zbb_exposure']/central['processed']
    names = [f'mu_{ch}' for ch in FLAVOURS]+[f'{k}_{ch}' for ch in FLAVOURS for k in BACKGROUND]
    return names, sig[has_background], bkg[has_background]*weight, counts[has_background], dict(mass_gev=mass, score=score)


def deviance(prediction, observed):
    """Poisson NLL relative to saturation, evaluated accurately at closure."""
    z = (prediction-observed)/observed
    small = np.abs(z)<1e-4
    u = z[small]
    return np.dot(observed[small],u*u*(.5-u/3.+u*u/4.))+np.dot(observed[~small],z[~small]-np.log1p(z[~small]))


def profile(s, b, data, counts):
    """Profile a positive background multiplier with an auxiliary MC count per bin."""
    a = 1.+counts/b
    c = a*s-data-counts
    root = np.sqrt(c*c+4*a*counts*s)
    x = np.empty_like(root)
    pos = c>0
    x[pos] = (2*counts*s)[pos]/(root+c)[pos]
    x[~pos] = (root-c)[~pos]/(2*a)[~pos]
    return x/b


def solve(sig, bkg, counts, truth, finite_mc):
    truth = np.asarray(truth, float)
    s, b = sig @ truth[:2], bkg @ truth[2:]
    data = s+b
    design = np.column_stack((sig,bkg))
    variance = data+b*b/counts if finite_mc else data
    info = (design.T/variance)@design
    np.linalg.cholesky(info)
    covariance = np.linalg.inv(info)
    scale = np.sqrt(info.diagonal())
    if np.array_equal(truth, np.ones_like(truth)):
        # The SM Asimov dataset is generated at the null point, so the MLE is
        # exactly truth.  The finite-MC likelihood is flat to ~1e-21 there and
        # L-BFGS-B can stop abnormally; return the exact Fisher result instead.
        # Non-unity injections still exercise the numerical solver below.
        return dict(injected=truth.tolist(), fitted=truth.tolist(), nll=0.0,
                    expected_covariance=covariance.tolist(),
                    expected_sigma_mu=np.sqrt(covariance.diagonal()[:2]).tolist())

    def objective(u):
        x = u/scale
        sp, bp = sig@x[:2], bkg@x[2:]
        beta = profile(sp, bp, data, counts) if finite_mc else np.ones_like(sp)
        mu = sp+beta*bp
        g = 1-data/mu
        nll = deviance(mu,data)+(deviance(beta*counts,counts) if finite_mc else 0.)
        return nll, np.r_[sig.T@g, bkg.T@(beta*g)]/scale

    fit = minimize(objective, scale, jac=True, method='L-BFGS-B',
                   bounds=[(0.,None)]*2+[(1e-8,None)]*bkg.shape[1],
                   options=dict(maxiter=5000,ftol=1e-14,gtol=1e-9))
    if not fit.success:
        raise ValueError(f'fit failed: {fit.message}')
    observed = fit.x/scale
    if not np.allclose(observed, truth, rtol=2e-5,atol=2e-5):
        raise ValueError(f'Asimov injection did not close: expected {truth}, fitted {observed}')
    return dict(injected=truth.tolist(), fitted=observed.tolist(), nll=float(fit.fun),
                expected_covariance=covariance.tolist(), expected_sigma_mu=np.sqrt(covariance.diagonal()[:2]).tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('signal', type=Path)
    p.add_argument('central', type=Path)
    p.add_argument('--out', type=Path, required=True)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--partial-closure', action='store_true', help='allow incomplete full-file coverage for an injection test only')
    mode.add_argument('--interim', action='store_true', help='report a preliminary Asimov fit using verified completed files only')
    a = p.parse_args()
    s, b = [json.loads(path.read_text()) for path in (a.signal, a.central)]
    excluded = b.get('excluded_unusable', {})
    if b['jobs_used']+len(b['incomplete'])+len(excluded) != b['jobs_total']:
        p.error('inclusive file coverage does not close')
    if b['incomplete'] and not (a.partial_closure or a.interim):
        p.error('inclusive background must be complete for the first fit')
    if any(c['processed']!=c['entries'] for c in b['coverage']):
        p.error('use only verified full-file outputs')
    names, sig, bkg, counts, bins = read_templates(s,b)
    injection = np.array([1.4,.65, .92,1.08,1.03, 1.05,.95,.97])
    closure = {tag:solve(sig,bkg,counts,injection,mc) for tag,mc in (('fixed_mc',False),('finite_central_mc',True))}
    expected = {} if a.partial_closure else {
        tag: solve(sig,bkg,counts,np.ones(len(names)),mc) for tag,mc in (('fixed_mc',False),('finite_central_mc',True))}
    digests = {}
    for path in (a.signal, a.central):
        with path.open('rb') as stream:
            digests[str(path)] = hashlib.file_digest(stream,'sha256').hexdigest()
    report = dict(job_coverage=[b['jobs_used'],b['jobs_total']], processed=b['processed'],
                  jobs_pending_or_unresolved=len(b['incomplete']), interim=a.interim,
                  excluded_unusable=excluded,
                  fit_bins=bins, bins_with_central_mc=len(counts), parameters=names, partial_closure=a.partial_closure,
                  signal_bf_benchmark={ch:s['theory'][ch]['partial_br_common_support'] for ch in FLAVOURS},
                  background_and_signal_yields=dict(zip(names,np.column_stack((sig,bkg)).sum(axis=0).tolist())),
                  input_sha256=digests,
                  injection_closure=closure, expected=expected,
                  note='Asimov, not data. Three central background scales per lepton flavour, shared across veto regions and score/mass bins. Joint binned templates, no angles or missing mass. Finite-central-MC variant profiles the total MC count per bin at fixed component fractions. Component shape and transfer systematics, signal MC uncertainty, non-Zbb backgrounds and outside-fiducial feed-in not included.')
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(f"Asimov injection closed in {len(counts)} bins at {b['processed']} verified Zbb MC events")


if __name__=='__main__':
    main()
