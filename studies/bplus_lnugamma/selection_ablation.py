#!/usr/bin/env python3
"""Measure fixed charged-channel loose alternatives and control purities on identical events."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from central_loose_report import count, inputs

BASE = ('pass_same_hemi', 'pass_b_proxy', 'pass_mvis', 'pass_pi0veto', 'pass_iso')
POINTS = {
    'baseline': 'both Eγ* solutions above threshold and thrust corrected-mass cut',
    'either_root': 'either Eγ* solution above threshold, unchanged corrected-mass cut',
    'hemisphere_missing': 'replace both reconstructed rest-energy and thrust corrected-mass cuts with E_miss_hemi > 2 GeV',
    'resolved_pi0_control': 'baseline except require a reconstructed π⁰ partner',
    'extra_displaced_track_control': 'baseline plus at least two displaced tracks in the candidate hemisphere',
    'anti_isolated_control': 'baseline except invert charged lepton isolation',
}


def points(r):
    f = lambda k: float(r[k])
    b = all(f(k) for k in BASE)
    mass_gate = f('pass_mcorr') == 1.
    if b and mass_gate and f('pass_egstar'):
        yield 'baseline'
        if f('n_disp_hemi') >= 2:
            yield 'extra_displaced_track_control'
    if b and mass_gate and f('pass_egstar_any'):
        yield 'either_root'
    if b and f('e_miss_hemi') > 2.:
        yield 'hemisphere_missing'
    if mass_gate and f('pass_egstar'):
        for point, cut in (('resolved_pi0_control','pass_pi0veto'),('anti_isolated_control','pass_iso')):
            if not f(cut) and all(f(k) for k in BASE if k!=cut):
                yield point


def report(paths):
    sources = set()
    n = 0
    n_event = Counter()
    pairs = {k:Counter() for k in POINTS}
    for path in paths:
        with inputs(path) as get:
            m = json.loads(get('manifest.json'))
            source = m['input']['path']
            if source in sources:
                raise ValueError(f'{path}: overlapping inputs')
            sources.add(source)
            n += count(m['input']['events_read'])
            rows = csv.DictReader(get('candidates.csv').splitlines())
        events = {k:set() for k in POINTS}
        frozen = set()
        for r in rows:
            identity = count(r['event_entry'])
            if float(r['pass_all']):
                frozen.add(identity)
            for k in points(r):
                events[k].add(identity)
                pairs[k][r['mc_pair_class']] += 1
        if events['baseline'] != frozen:
            raise ValueError(f'{path}: baseline does not reproduce frozen selection')
        for k,e in events.items():
            n_event[k] += len(e)
    return dict(input_events=n, source_files=len(sources), gates=POINTS,
                results={k:dict(events=n_event[k], pairs=sum(pairs[k].values()), ancestry=pairs[k]) for k in POINTS},
                note='Loose design diagnostics, not tuned cuts or physical signal/background yields. Regions may overlap at event level when distinct pairs pass different cuts.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs', type=Path, nargs='+')
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    args.out.write_text(json.dumps(report(args.inputs), indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
