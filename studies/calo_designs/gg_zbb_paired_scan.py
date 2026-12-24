#!/usr/bin/env python3
"""Scan pre/post veto yields on the already verified paired inclusive archives."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import tarfile

from gg_zbb_paired_gate import fraction

ARMS = ('reference', 'alternative')
STAGES = ('pre', 'post')
REGIONS = ('signal_window', 'sidebands')
SCORES = (.9, .99, .995, .999, .9995)


def scan(root, reference):
    expected = reference['generated_events']
    narrow_lo, narrow_hi = reference['selection']['mass_window_gev']
    if SCORES[-1] != reference['selection']['score_min_exclusive']:
        raise ValueError('the archived gate must match the last scan threshold')
    first, chunks = reference['first_seed'], reference['chunks']
    totals = Counter()
    candidates = Counter()
    n = 0
    for seed in range(first, first + chunks):
        path = root / f'chunk_{seed:09d}' / 'paired.tar.gz'
        with tarfile.open(path, 'r:gz') as ar:
            def text(name):
                with ar.extractfile(name) as stream:
                    return stream.read().decode()

            meta = dict(line.split('=', 1) for line in text('generated.txt').splitlines())
            if meta.get('scenario', 'inclusive') != 'inclusive' or int(meta['seed']) != seed:
                raise ValueError(f'{path}: wrong scenario or seed')
            n += int(meta['events'])
            seen = {key: set() for key in ((r, s, a, st) for r in REGIONS for s in SCORES for a in ARMS for st in STAGES)}
            for arm in ARMS:
                for row in csv.DictReader(text(f'scored/{arm}.csv').splitlines()):
                    score = float(row['score'])
                    mass = float(row['mass_gev'])
                    if not (4.6 <= mass <= 6 and score > SCORES[0]):
                        continue
                    region = 'signal_window' if narrow_lo <= mass <= narrow_hi else 'sidebands'
                    for s in SCORES:
                        if score <= s:
                            break
                        for st in STAGES if row['veto_pass'] == '1' else STAGES[:1]:
                            key = (region, s, arm, st)
                            seen[key].add(row['event_id'])
                            candidates[key, row['component']] += 1
            for r in REGIONS:
                for s in SCORES:
                    for st in STAGES:
                        ref, alt = (seen[r, s, arm, st] for arm in ARMS)
                        totals[r, s, st, 'both'] += len(ref & alt)
                        totals[r, s, st, 'reference_only'] += len(ref - alt)
                        totals[r, s, st, 'alternative_only'] += len(alt - ref)
    if n != expected:
        raise ValueError('scan and verified archive denominator disagree')
    rows = []
    for r in REGIONS:
        for s in SCORES:
            for st in STAGES:
                table = {k: totals[r, s, st, k] for k in ('both', 'reference_only', 'alternative_only')}
                table['neither'] = n - sum(table.values())
                if r == 'signal_window' and s == SCORES[-1] and table != reference['paired'][st]['table']:
                    raise ValueError(f'{st}: tight scan and verified paired table disagree')
                rows.append(dict(region=r, score_gt=s, stage=st, paired=table,
                                 arms={a: fraction(table['both'] + table[f'{a}_only'], n) for a in ARMS},
                                 candidates={a: {c: k for (key, c), k in candidates.items()
                                                 if key == (r, s, a, st)} for a in ARMS}))
    return dict(events=n, mass_window_gev=[narrow_lo, narrow_hi], wide_window_gev=[4.6, 6.0], points=rows)


def plot(path, result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout='constrained', sharey=True)
    low, high = result['mass_window_gev']
    for region, ax in zip(REGIONS, axes):
        for arm, c in zip(ARMS, ['C0', 'C1']):
            for stage, fmt in [('pre', 'o--'), ('post', 's-')]:
                points = [p for p in result['points'] if p['region'] == region and p['stage'] == stage]
                ys = [p['arms'][arm]['k'] for p in points]
                ax.plot(range(len(ys)), ys, fmt, color=c, label=f'{arm}, {stage}-veto')
        ax.set(xticks=range(len(SCORES)), xticklabels=SCORES, xlabel='Exclusive minimum BDT score', yscale='symlog')
        ax.set_title(f'{low:g}–{high:g} GeV' if region == REGIONS[0] else 'Sidebands within 4.6–6.0 GeV')
    axes[0].set_ylabel('Selected unique MC events')
    axes[-1].legend(fontsize=8)
    fig.suptitle(f'Same-event inclusive Z→bb · {result["events"]:,} events · detector granularity and veto')
    fig.savefig(path, dpi=145)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive_root', type=Path)
    p.add_argument('verified_gate', type=Path)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--plot', type=Path, required=True)
    a = p.parse_args()
    result = scan(a.archive_root, json.loads(a.verified_gate.read_text()))
    plot(a.plot, result)
    a.out.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
