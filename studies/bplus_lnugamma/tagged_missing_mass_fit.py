#!/usr/bin/env python3
"""Compare corrected-mass and tagged-missing-mass template fits.

The same event selection is used for both observables: the highest frozen-BDT
candidate per event above the frozen threshold.  Signal and Z->bb background
templates are built from the 10k tag-statistics samples.  The fit fixes the
background normalisation to the selected Z->bb count and extracts the signal
yield; this is a shape/observable comparison, not a replacement for the frozen
full-statistics corrected-mass fit.

The tagged mass is the opposite-hemisphere missing mass from
``tagged_missing_mass.py --tag-mode hemisphere``.  The FEI partial-tag branch is
not used here: a truth-matched FEI candidate was found to be only a partial B
reconstruction, so its subtraction does not close the event.
"""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from iminuit import Minuit
from xgboost import XGBClassifier

M_B = 5.27934


def get_float(row, key):
    try:
        value = float(row.get(key, ''))
    except (TypeError, ValueError):
        return np.nan
    return value


def truthy(value):
    return str(value).strip().lower() in ('1', '1.0', 'true')


def read_tagged(path):
    out = {}
    for row in csv.DictReader(path.open()):
        if not truthy(row.get('tagged', 0)):
            continue
        entry = int(float(row['event_entry']))
        # The branch writes one row per selected candidate.  Keep the first;
        # the fit joins on the max-BDT candidate below.
        out.setdefault(entry, row)
    return out


def score_candidates(path, model, features, threshold, direct):
    rows = list(csv.DictReader(path.open()))
    candidates = [r for r in rows
                  if truthy(r.get('pass_same_hemi', 0))
                  and truthy(r.get('pass_b_proxy', 0))]
    if direct:
        candidates = [r for r in candidates
                      if r.get('mc_pair_class') == 'same_B_direct_photon']
    if not candidates:
        return {}
    x = np.asarray([[get_float(r, k) for k in features] for r in candidates],
                   dtype=np.float32)
    x[~np.isfinite(x)] = np.nan
    scores = model.predict_proba(x)[:, 1]
    best = {}
    for row, score in zip(candidates, scores):
        entry = int(float(row['event_entry']))
        if entry not in best or score > best[entry][0]:
            best[entry] = (float(score), row)
    return {e: v for e, v in best.items() if v[0] >= threshold}


def arrays(signal_path, background_path, signal_candidates, background_candidates,
           model_dir, threshold, variable):
    metadata = json.loads((model_dir / 'report.json').read_text())
    features = tuple(metadata['features'])
    model = XGBClassifier(n_jobs=1)
    model.load_model(model_dir / 'classifier.json')
    sig_tagged = read_tagged(signal_path)
    bkg_tagged = read_tagged(background_path)
    sig_best = score_candidates(signal_candidates, model, features, threshold, True)
    bkg_best = score_candidates(background_candidates, model, features, threshold, False)
    signal, background = [], []
    for entry, (score, row) in sig_best.items():
        tagged = sig_tagged.get(entry)
        if tagged is None:
            continue
        value = tagged.get(variable, '')
        if value != '':
            signal.append(float(value))
    for entry, (score, row) in bkg_best.items():
        tagged = bkg_tagged.get(entry)
        if tagged is None:
            continue
        value = tagged.get(variable, '')
        if value != '':
            background.append(float(value))
    return np.asarray(signal), np.asarray(background), features, metadata


def hist(values, edges):
    h, _ = np.histogram(values, bins=edges)
    return h.astype(float)


def fit_one(signal, background, edges, float_background=False):
    if not len(signal) or not len(background):
        return {'n_signal': int(len(signal)), 'n_background': int(len(background)),
                'status': 'insufficient'}
    hs, hb = hist(signal, edges), hist(background, edges)
    s = hs / hs.sum()
    b = hb / hb.sum()
    s0, b0 = float(len(signal)), float(len(background))
    # Asimov data at the sample counts; the fitted signal yield is the
    # parameter of interest.  The background is fixed unless requested.
    data = s0 * s + b0 * b
    mask = (s > 0) | (b > 0)
    s, b, data = s[mask], b[mask], data[mask]

    def nll(signal_yield, background_yield):
        mu = signal_yield * s + background_yield * b
        mu = np.maximum(mu, 1e-12)
        return float(np.sum(mu - data * np.log(mu)))

    if float_background:
        m = Minuit(nll, signal_yield=s0, background_yield=b0)
        m.limits = [(0, 10 * max(s0, 1)), (0, 10 * max(b0, 1))]
    else:
        m = Minuit(lambda signal_yield: nll(signal_yield, b0), signal_yield=s0)
        m.limits = [(0, 10 * max(s0, 1))]
    m.errordef = Minuit.LIKELIHOOD
    m.migrad()
    m.hesse()
    result = {
        'n_signal': int(len(signal)), 'n_background': int(len(background)),
        'signal_yield': float(m.values[0]),
        'signal_error': float(m.errors[0]),
        'relative_error': float(m.errors[0] / m.values[0]) if m.values[0] else None,
        'background_yield': float(m.values[1]) if float_background else b0,
        'background_fixed': not float_background,
        'valid': bool(m.valid),
        'fval': float(m.fval),
    }
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--signal-csv', type=Path, required=True)
    ap.add_argument('--background-csv', type=Path, required=True)
    ap.add_argument('--signal-candidates', type=Path, required=True)
    ap.add_argument('--background-candidates', type=Path, required=True)
    ap.add_argument('--model-dir', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--float-background', action='store_true')
    ap.add_argument('--threshold', type=float, default=None)
    args = ap.parse_args()
    meta = json.loads((args.model_dir / 'report.json').read_text())
    threshold = float(meta['threshold']) if args.threshold is None else args.threshold
    edges_corr = np.linspace(0.0, 10.0, 41)
    edges_tag = np.linspace(0.0, 60.0, 41)
    out = {'model_dir': str(args.model_dir), 'threshold': threshold,
           'same_event_selection': 'max BDT candidate per event; signal direct truth only',
           'note': 'Shape/observable comparison on the tag-statistics 10k samples; '
                   'the background normalisation is the selected Z->bb count and is fixed '
                   'unless --float-background is set. Not a replacement for the frozen '
                   'full-statistics corrected-mass fit.'}
    for name, variable, edges in (
            ('corrected_mass', 'm_corr', edges_corr),
            ('tagged_missing_mass', 'tag_miss', edges_tag)):
        sig, bkg, features, metadata = arrays(
            args.signal_csv, args.background_csv, args.signal_candidates,
            args.background_candidates, args.model_dir, threshold, variable)
        out[name] = fit_one(sig, bkg, edges, args.float_background)
        out[name]['signal_quantiles'] = quantiles(sig)
        out[name]['background_quantiles'] = quantiles(bkg)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')
    print(json.dumps(out, indent=2))


def quantiles(values):
    if len(values) == 0:
        return {}
    lo, med, hi = np.percentile(values, [16, 50, 84])
    return {'q16': float(lo), 'median': float(med), 'q84': float(hi),
            'central68_half_width': float((hi - lo) / 2.0)}


if __name__ == '__main__':
    main()
