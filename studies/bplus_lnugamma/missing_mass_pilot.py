#!/usr/bin/env python3
"""Missing-mass resolution pilot from existing central_loose output directories.

The observable is the full-event Z-constrained missing mass

    m_miss^2 = (sqrt(s), 0, 0, 0 - sum_i p_i)^2

as stored in ``m_miss2_event``.  This is a diagnostic of the reconstructed
visible event, not a tag-B mass-constrained fit.  The script keeps the non-b
preselection fixed and removes the corrected-mass cut by default, because a
missing-mass fit must not be sculpted by the corrected-mass gate it is meant to
replace.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

BASE = ('pass_same_hemi', 'pass_egstar', 'pass_mvis', 'pass_pi0veto', 'pass_iso')
TAG = {
    'same': 'pass_b_proxy_same_hemi',
    'opposite': 'pass_b_proxy_opposite_hemi',
    'either': 'pass_b_proxy_either_hemi',
    'both': 'pass_b_proxy_both_hemi',
}


def truthy(value):
    return str(value).strip().lower() in ('1', '1.0', 'true')


def read_events(directory):
    with (directory / 'manifest.json').open() as handle:
        manifest = json.load(handle)
    return int(manifest['input']['events_read'])


def quantiles(values):
    if not values:
        return None
    lo, med, hi = np.quantile(values, [0.16, 0.50, 0.84])
    return {
        'n': len(values),
        'q16': float(lo),
        'median': float(med),
        'q84': float(hi),
        'central68_low': float(lo),
        'central68_high': float(hi),
        'central68_half_width': float((hi - lo) / 2.0),
    }


def one(directory, direct, tag, require_mcorr):
    rows = list(csv.DictReader((directory / 'candidates.csv').open()))
    if not rows:
        raise ValueError(f'{directory}: no candidates')
    tag_field = TAG[tag]
    selected = [
        r for r in rows
        if all(truthy(r.get(k, '0')) for k in BASE)
        and truthy(r.get(tag_field, '0'))
        and (not require_mcorr or truthy(r.get('pass_mcorr', '0')))
    ]
    if direct:
        selected = [r for r in selected if r.get('mc_pair_class') == 'same_B_direct_photon']

    # m_miss2_event is event-level.  Keep one value per event and check that
    # candidate rows sharing an event agree.
    by_event = {}
    for row in selected:
        event = int(float(row['event_entry']))
        value = float(row['m_miss2_event'])
        if event in by_event and not np.isclose(by_event[event], value, atol=1e-9, rtol=0):
            raise ValueError(f'{directory}:{event}: inconsistent m_miss2_event')
        by_event[event] = value
    values = np.asarray(list(by_event.values()), dtype=float)
    positive = np.sqrt(np.maximum(values, 0.0))
    fractions = None
    if len(values):
        fractions = {
            'abs_m_miss2_lt_10': float(np.mean(np.abs(values) < 10.0)),
            'abs_m_miss2_lt_25': float(np.mean(np.abs(values) < 25.0)),
            'm_miss2_0_to_25': float(np.mean((values >= 0.0) & (values < 25.0))),
            'm_miss2_0_to_100': float(np.mean((values >= 0.0) & (values < 100.0))),
        }
    return {
        'directory': str(directory),
        'tag': tag,
        'require_mcorr': bool(require_mcorr),
        'direct_truth_filter': bool(direct),
        'processed_events': read_events(directory),
        'base_events': len(by_event),
        'm_miss2_gev2': quantiles(values.tolist()),
        'm_miss_gev_positive_root': quantiles(positive.tolist()),
        'fractions': fractions,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', action='append', required=True,
                        help='label=directory; repeat for each sample')
    parser.add_argument('--direct', action='append', default=[],
                        help='label whose candidates must be same_B_direct_photon')
    parser.add_argument('--tag', choices=tuple(TAG), default='same')
    parser.add_argument('--require-mcorr', action='store_true',
                        help='keep the frozen corrected-mass gate (default: remove it)')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()

    direct = set(args.direct)
    samples = {}
    for item in args.sample:
        if '=' not in item:
            parser.error(f'--sample must be label=directory: {item}')
        label, directory = item.split('=', 1)
        samples[label] = one(Path(directory), label in direct, args.tag, args.require_mcorr)

    output = {
        'observable': 'm_miss2_event = (sqrt(s) - sum E_vis)^2 - |sum p_vis|^2',
        'base_cuts': list(BASE),
        'tag': args.tag,
        'tag_field': TAG[args.tag],
        'corrected_mass_gate': bool(args.require_mcorr),
        'samples': samples,
        'caveat': 'Diagnostic only: no tag-B mass constraint, no background normalisation, no fit. '
                  'The full-event missing mass contains tag-side invisible energy and detector losses.',
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
