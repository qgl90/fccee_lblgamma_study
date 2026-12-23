#!/usr/bin/env python3
"""Apply a frozen charged-channel BDT to independent central inclusive Zbb files."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest
from xgboost import XGBClassifier

from central_loose_report import count
from central_loose_task import CATALOG
from charged_bdt_pilot import FEATURES, INVARIANT_MASS_POLICY, LEGACY_PARTNER_POLICY, get_table


def score(inputs, frozen, classifier, expected):
    metadata = json.loads(frozen.read_text())
    if tuple(metadata['features']) != FEATURES:
        raise ValueError('frozen feature order disagrees with the scorer')
    forbidden = {p for sources in metadata['split_sources'].values() for p in sources}
    policy = metadata.get('partner_policy', LEGACY_PARTNER_POLICY)
    veto500 = policy == INVARIANT_MASS_POLICY
    catalogue = set(CATALOG.read_text().splitlines())
    model = XGBClassifier(n_jobs=1)
    model.load_model(classifier)
    seen = set()
    totals = Counter()
    bdt_classes = Counter()
    surviving_veto_classes = Counter()
    by_file = []
    selected_rows = []
    for path in inputs:
        source, n, rows = get_table(path, policy=policy)
        if source in forbidden or source in seen or source not in catalogue or source not in expected:
            raise ValueError(f'{source}: not an independent planned central input')
        if n != expected[source]:
            raise ValueError(f'{source}: expected {expected[source]} events, got {n}')
        seen.add(source)
        candidates = [r for r in rows if all(float(r[k]) for k in ('pass_same_hemi', 'pass_b_proxy'))]
        baseline = {count(r['event_entry']) for r in rows if float(r['pass_all'])}
        best = {}
        if candidates:
            x = np.asarray([[float(r[k]) if r[k] else np.nan for k in FEATURES] for r in candidates], np.float32)
            x[~np.isfinite(x)] = np.nan
            for r, prediction in zip(candidates, model.predict_proba(x)[:, 1]):
                entry = count(r['event_entry'])
                if entry >= n or r['input_file'] != Path(source).name:
                    raise ValueError(f'{source}: invalid charged-candidate event key')
                if entry not in best or prediction > best[entry][0]:
                    best[entry] = prediction, r
        chosen = {entry: r for entry, (v, r) in best.items() if v >= metadata['threshold']}
        bdt_classes.update(r['mc_pair_class'] for r in chosen.values())
        selected_rows.extend(dict(source=source, bdt_score=float(best[entry][0]), **r)
                             for entry, r in sorted(chosen.items()))
        if veto500:
            tagged = [r for r in chosen.values() if not float(r['pass_neutral_veto_500'])]
            surviving_veto_classes.update(r['mc_pair_class'] for r in chosen.values() if float(r['pass_neutral_veto_500']))
        parts = Counter(events=n, baseline=len(baseline), bdt=len(chosen), both=len(baseline & chosen.keys()),
                        bdt_e=sum(count(r['lepton_flavour']) == 11 for r in chosen.values()),
                        bdt_mu=sum(count(r['lepton_flavour']) == 13 for r in chosen.values()))
        if veto500:
            parts.update(baseline_veto500=len({count(r['event_entry']) for r in rows
                                               if float(r['pass_all']) and float(r['pass_neutral_veto_500'])}),
                         bdt_veto500=len(chosen)-len(tagged),
                         bdt_pi0_tag=sum(int(float(r['tag_pi0_500'])) for r in tagged),
                         bdt_eta_tag=sum(int(float(r['tag_eta_500'])) for r in tagged))
        totals.update(parts)
        by_file.append(dict(input=source, **parts))
    if seen != expected.keys():
        raise ValueError(f'missing {len(expected.keys()-seen)} planned sources')
    n, k = totals['events'], totals['bdt']
    ci = binomtest(k, n, alternative='less').proportion_ci(.90)
    # Project only the frozen central classifier gate, not the final background.
    norm = json.loads((CATALOG.parent/'radiative_bf_reference.json').read_text())
    zbb = norm['N_Z'] * norm['B_Zbb']
    v = totals['bdt_veto500']
    veto = (dict(retained=v, leakage_per_event=v/n,
                 leakage_upper90=binomtest(v, n, alternative='less').proportion_ci(.90).high,
                 ancestry=surviving_veto_classes) if veto500 else None)
    return dict(threshold=metadata['threshold'], central=totals, by_file=by_file, bdt_ancestry=bdt_classes,
                veto500=veto, selected_rows=selected_rows, rate=k/n, rate_upper90=ci.high, zbb_exposure=zbb,
                central_projected=zbb*k/n,
                central_projected_upper90=zbb*ci.high,
                note='Central inclusive leakage at the frozen pilot threshold. Counting-only bound; no generator, selection or detector systematic and not the total background.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('jobs', type=Path)
    p.add_argument('archive_root', type=Path)
    p.add_argument('model_dir', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    jobs = [json.loads(line) for line in a.jobs.read_text().splitlines()]
    if not jobs or len({j['meta']['source'] for j in jobs}) != len(jobs):
        p.error('expected distinct planned source files')
    files = [a.archive_root/j['dest_subdir']/'central_loose.tar.gz' for j in jobs]
    expected = {j['meta']['source']: j['meta']['requested'] for j in jobs}
    a.out.write_text(json.dumps(score(files, a.model_dir/'report.json', a.model_dir/'classifier.json', expected),
                                indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
