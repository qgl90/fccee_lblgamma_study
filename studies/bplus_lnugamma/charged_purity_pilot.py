#!/usr/bin/env python3
"""Central-only signal fraction at a named hard-photon model benchmark."""
import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import binomtest

from central_loose_report import count
from reweight_phsp import run
from theory import PAPER_INPUTS


def signal_templates(rows, weights, theory, n_charged, binning):
    """Retain generated flavour to scale the two branching fractions independently."""
    m_edges = np.asarray(binning['mass_edges_gev'], dtype=float)
    s_edges = np.asarray(binning['score_edges'], dtype=float)
    shape = len(m_edges)-1, len(s_edges)-1
    cells = {}
    for r in rows:
        if r['component'] == 'central':
            continue
        origin, w = weights[r['input_file'], count(r['event_entry'])]
        if not w:
            continue
        index = (np.searchsorted(m_edges, float(r['m_corr']), side='right')-1,
                 min(shape[1]-1, np.searchsorted(s_edges, float(r['bdt_score']), side='right')-1))
        if any(not 0 <= i < size for i, size in zip(index, shape)):
            raise ValueError('signal candidate outside fit bins')
        region = 'pass' if count(r['pass_neutral_veto_500']) else 'neutral_tag'
        key = (origin, r['channel'], region, r['component'])
        if key not in cells:
            cells[key] = np.zeros(shape, dtype=int), np.zeros(shape), np.zeros(shape)
        events, yield_, sumw2 = cells[key]
        expected = w*n_charged/theory[origin]['generated_events']
        events[index] += 1
        yield_[index] += expected
        sumw2[index] += expected**2
    return dict(mass_edges_gev=binning['mass_edges_gev'], score_edges=binning['score_edges'],
                components=[dict(generated_flavour=g, selected_flavour=c, region=r, component=k,
                                 raw_events=n.tolist(), expected=s.tolist(), sum_squared_event_weights=q.tolist())
                            for (g,c,r,k), (n,s,q) in sorted(cells.items())])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('templates', type=Path)
    parser.add_argument('truth', type=Path)
    parser.add_argument('exposure', type=Path)
    parser.add_argument('--fu', type=float, required=True, help='assumed charged-B production fraction per b hadron')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--binning', type=Path, help='validated central template JSON specifying the mass and score axes')
    args = parser.parse_args()
    if not 0 < args.fu < 1:
        parser.error('--fu must be an explicit fraction between zero and one')
    meta = json.loads((args.templates/'mass_templates.json').read_text())
    norm = json.loads(args.exposure.read_text())
    zbb = norm['N_Z']*norm['B_Zbb']
    n_charged = zbb*norm['two_b_hadrons']*args.fu
    n_bkg = meta['denominators']['central_input']
    with (args.templates/'candidate_templates.csv').open() as stream:
        all_rows = list(csv.DictReader(stream))
    rows = [r for r in all_rows if count(r['pass_neutral_veto_500'])]
    weights, theory = {}, {}
    for ch in ('e', 'mu'):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            model = run(args.truth, out, ch, 1., PAPER_INPUTS, True, True, True, finite_mass=True)
            theory[ch] = model
            with (out/'weights.csv').open() as f:
                for r in csv.DictReader(f):
                    key = Path(r['input_file']).name, count(r['event_entry'])
                    if key in weights:
                        raise ValueError(f'duplicate truth key {key}')
                    weights[key] = ch, float(r['partial_br_importance_weight'])
            if model['generated_events'] != meta['denominators'][f'{ch}_input']:
                raise ValueError('theory weights and template generated counts differ')
    fractions = {}
    for threshold in (.9, .97, meta['bdt_threshold'], .988, .9885, .9887, .99):
        for lo, hi in ((0., float('inf')), (4.8, 5.6)):
            for ch in ('e', 'mu'):
                sel = [r for r in rows if r['channel']==ch and float(r['bdt_score'])>=threshold and lo<=float(r['m_corr'])<hi]
                signal = np.zeros(theory[ch]['generated_events'])
                feed = {s: 0. for s in theory}
                nb = raw_signal = 0
                for r in sel:
                    if r['component']=='central':
                        nb += 1
                    else:
                        i = count(r['event_entry'])
                        origin, w = weights[r['input_file'],i]
                        if r['component']=='signal_fiducial_direct':
                            if origin!=ch or signal[i]!=0 or w<=0:
                                raise ValueError('fiducial direct signal mismatch')
                            signal[i] = w
                            raw_signal += 1
                        elif r['component']=='signal_other_candidate':
                            feed[origin] += w
                s = n_charged*signal.mean()
                s_err = n_charged*signal.std(ddof=1)/np.sqrt(signal.size)
                b = zbb*nb/n_bkg
                b_lo = zbb*binomtest(nb,n_bkg,alternative='greater').proportion_ci(.90).low
                b_hi = zbb*binomtest(nb,n_bkg,alternative='less').proportion_ci(.90).high
                crossfeed = n_charged*sum(w/theory[k]['generated_events'] for k,w in feed.items())
                if not nb:
                    fraction = None
                else:
                    fraction = s/(s+b+crossfeed)
                fractions.setdefault(ch,[]).append(dict(score_min=threshold,mass_gev=(lo,hi if np.isfinite(hi) else 'inf'),
                    signal_mc=raw_signal,central_mc=nb,signal=float(s),signal_mc_error=float(s_err),
                    central=b,central_counting_limits_90=[b_lo,b_hi],fiducial_self_crossfeed=crossfeed,
                    signal_fraction=fraction,signal_fraction_at_central_upper=float(s/(s+b_hi+crossfeed)),
                    signal_scale_for_10_percent=float(b/(9*s-crossfeed)) if nb and 9*s>crossfeed else None))
    result = dict(inputs=dict(templates=str(args.templates),truth=str(args.truth),exposure=str(args.exposure)),
                  zbb_exposure=zbb,central_input=n_bkg,fu_assumption=args.fu,theory=theory,regions=fractions,
                  note='Truncated theory rate and response benchmark, not a branching-fraction measurement, optimized working point, or fit. Uses E_gamma* > 1 GeV with finite-mass NLL, analytic power corrections and lambda_B=0.35 GeV. Outside-fiducial feed-in and non-Zbb backgrounds excluded. A zero central count gives an upper limit, not zero yield.')
    if args.binning is not None:
        binning = json.loads(args.binning.read_text())
        if meta['bdt_threshold'] not in binning['score_edges']:
            raise ValueError('fit binning does not include the frozen BDT threshold')
        result['signal_templates'] = signal_templates(all_rows, weights, theory, n_charged, binning)
        result['signal_templates']['bdt_threshold'] = meta['bdt_threshold']
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
