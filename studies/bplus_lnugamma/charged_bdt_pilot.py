#!/usr/bin/env python3
"""Train a small observable-only charged-channel BDT; no rare-tail projection."""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest
from sklearn.metrics import roc_auc_score
from xgboost import XGBClassifier

from central_loose_report import count, inputs
from central_loose import INVARIANT_MASS_POLICY, NEUTRAL_VETO_ENERGY, NEUTRAL_VETO_WINDOWS

LEGACY_PARTNER_POLICY = 'symmetric_same_hemisphere'
VETO500_SETTINGS = dict(partner_min_energy_gev=NEUTRAL_VETO_ENERGY, windows_gev=NEUTRAL_VETO_WINDOWS)

FEATURES = ('lepton_p', 'lepton_iso_charged', 'lepton_iso_neutral', 'photon_e',
            'photon_dr_lepton', 'photon_mgg_pi0_distance', 'm_vis', 'm_corr',
            'hybrid_n_roots', 'e_gamma_star_min', 'e_gamma_star_max', 'e_miss_hemi',
            'm_miss2_event', 'n_disp_hemi', 'n_disp_other')


def digest(key):
    return hashlib.blake2b(key.encode(), digest_size=8, person=b'charged-bdt').digest()


def get_table(path, *, policy=LEGACY_PARTNER_POLICY):
    with inputs(path) as get:
        manifest = json.loads(get('manifest.json'))
        cfg = manifest['configuration']
        if cfg['pi0_partner_policy'] != policy:
            raise ValueError(f'{path}: expected veto-feature definition {policy}')
        if policy == INVARIANT_MASS_POLICY and cfg['neutral_veto_500'] != VETO500_SETTINGS:
            raise ValueError(f'{path}: 500 MeV veto settings disagree with the analysis')
        rows = list(csv.DictReader(get('candidates.csv').splitlines()))
    i = manifest['input']
    if i['entry_start'] != 0 or i['entry_stop'] != i['events_read']:
        raise ValueError(f'{path}: expected a zero-based pilot prefix')
    return i['path'], i['events_read'], rows


def load(archives, signals, truth_path, model_dir, policy):
    # Central files never straddle folds. Forced events, not individual candidates, are split.
    central = sorted((get_table(p, policy=policy) for p in archives), key=lambda t: digest(t[0]))
    if len(central) != 16 or len({t[0] for t in central}) != 16:
        raise ValueError('expected the frozen 16 distinct central source files')
    truth = {}
    with truth_path.open() as f:
        for r in csv.DictReader(f):
            key = Path(r['input_file']).name, count(r['event_entry'])
            if key in truth:
                raise ValueError('more than one forced signal chain per source entry')
            truth[key] = (float(r['egamma_star']), count(r['b_index']))
    weights = {}
    for flavour in ('e', 'mu'):
        for model in ('massive', 'massless'):
            with (model_dir/f'{flavour}_1_{model}'/'weights.csv').open() as f:
                for r in csv.DictReader(f):
                    key = (Path(r['input_file']).name, count(r['event_entry']), model)
                    if key in weights:
                        raise ValueError('more than one theory weight per event/model')
                    weights[key] = float(r['partial_br_importance_weight'])
    events, rows, source_sets = {}, [], {k: [] for k in ('train', 'calibrate', 'test')}
    signal_tables = [(s, get_table(p, policy=policy)) for s, p in zip(('e', 'mu'), signals)]
    for sample, (src, n, table) in [('central', t) for t in central] + signal_tables:
        name = Path(src).name
        if sample == 'central':
            i = next(i for i, t in enumerate(central) if t[0] == src)
            fold = 'train' if i < 8 else 'calibrate' if i < 12 else 'test'
            source_sets[fold].append(src)
        for entry in range(n):
            key = name, entry
            if key in events:
                raise ValueError('duplicate input event key')
            if sample == 'central':
                events[key] = sample, fold, True, None
            else:
                part = int.from_bytes(digest(f'{name}:{entry}'), 'big') % 20
                fold = 'train' if part < 10 else 'calibrate' if part < 15 else 'test'
                eg, parent = truth[key]
                events[key] = sample, fold, eg > 1., parent
        for r in table:
            if r['input_file'] != name or not 0 <= count(r['event_entry']) < n:
                raise ValueError('candidate provenance mismatch')
            if not all(float(r[k]) for k in ('pass_same_hemi', 'pass_b_proxy')):
                continue
            key = name, count(r['event_entry'])
            sample, fold, fiducial, parent = events[key]
            direct = (sample != 'central' and fiducial and r['mc_lepton_origin'] == 'b_hadron'
                      and r['mc_pair_class'] == 'same_B_direct_photon'
                      and count(r['mc_lepton_b_ancestor_index']) == parent)
            rows.append((key, sample, fold, direct, bool(float(r['pass_all'])),
                         np.asarray([float(r[x]) if r[x] else np.nan for x in FEATURES], np.float32)))
    return events, rows, weights, source_sets, [table[0] for _, table in signal_tables]


def score_events(events, rows):
    train = [r for r in rows if r[2] == 'train' and (r[1] == 'central' or r[3])]
    x = np.stack([r[-1] for r in train]); y = np.array([r[3] for r in train]); x[~np.isfinite(x)] = np.nan
    if not y.any() or y.all():
        raise ValueError('training sample must contain both direct signal and inclusive background')
    multiplicity = Counter(r[0] for r in train)
    weight = np.array([1/multiplicity[r[0]] for r in train])
    weight[y] *= weight[~y].sum()/weight[y].sum()
    model = XGBClassifier(n_estimators=100, max_depth=2, learning_rate=.05, min_child_weight=3,
                          random_state=756, n_jobs=1)
    model.fit(x, y, sample_weight=weight)
    x = np.stack([r[-1] for r in rows]); x[~np.isfinite(x)] = np.nan
    scores = model.predict_proba(x)[:, 1]
    # Only the highest-scoring candidate is kept; truth is consulted afterwards.
    best = {}
    baseline = set()
    for r, score in zip(rows, scores):
        key, sample, _, direct, passed, _ = r
        if passed and (sample == 'central' or direct):
            baseline.add(key)
        if key not in best or score > best[key][0]:
            best[key] = float(score), direct
    default = (-1., False)
    cal = [best[key][0] for key, (s, f, fid, _) in events.items()
           if s != 'central' and f == 'calibrate' and fid and best.get(key, default)[1]]
    target = sum(k in baseline for k, (s, f, _, _) in events.items() if s != 'central' and f == 'calibrate')
    if not 1 <= target <= len(cal):
        raise ValueError('cannot match the loose reference efficiency in calibration events')
    threshold = sorted(cal, reverse=True)[target-1]
    return model, best, baseline, threshold


def report(events, best, baseline, threshold, weights):
    out = {}
    for sample in ('central', 'e', 'mu'):
        keys = [k for k, (s, f, fid, _) in events.items() if s == sample and f == 'test' and fid]
        lhs = set(keys) & baseline
        rhs = {k for k in keys if k in best and best[k][0] >= threshold and (sample == 'central' or best[k][1])}
        lost, gained = len(lhs-rhs), len(rhs-lhs)
        out[sample] = dict(events=len(keys), baseline=len(lhs), bdt=len(rhs), both=len(lhs&rhs),
                           baseline_only=lost, bdt_only=gained, paired_p=binomtest(gained,lost+gained).pvalue if lost+gained else None)
        if sample != 'central':
            out[sample]['model_weighted_efficiency'] = {}
            for model in ('massive', 'massless'):
                w = {k: weights[k+(model,)] for k in keys}
                out[sample]['model_weighted_efficiency'][model] = {label: sum(w[k] for k in selected)/sum(w.values())
                    for label, selected in [('baseline', lhs), ('bdt', rhs)]}
    keys = [(k,s) for k, (s,f,fid,_) in events.items() if f == 'test' and fid]
    auc = roc_auc_score([s!='central' for k,s in keys], [best.get(k, (-1., False))[0] for k,s in keys])
    return out, float(auc)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--central', type=Path, nargs='+', required=True)
    p.add_argument('--signal', type=Path, nargs=2, required=True, metavar=('ELECTRON', 'MUON'))
    p.add_argument('--truth', type=Path, required=True)
    p.add_argument('--theory-weights', type=Path, required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--partner-policy', choices=(LEGACY_PARTNER_POLICY, INVARIANT_MASS_POLICY),
                   default=LEGACY_PARTNER_POLICY)
    a = p.parse_args()
    events, rows, weights, sources, signal_sources = load(a.central, a.signal, a.truth, a.theory_weights, a.partner_policy)
    model, best, baseline, threshold = score_events(events, rows)
    results, auc = report(events, best, baseline, threshold, weights)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    model.save_model(a.out_dir/'classifier.json')
    result = dict(features=FEATURES, split_sources=sources, threshold=threshold, auc_any_candidate=auc, test=results,
                  partner_policy=a.partner_policy, signal_sources=signal_sources,
                  note='Held-out central files and separate forced signal events; threshold from calibration signal only. '
                       'Baseline accepts any correctly matched candidate whereas BDT requires the top candidate to match. '
                       'No signal production rates, optimized operating point, rare-tail extrapolation, or final sensitivity.')
    (a.out_dir/'report.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    with (a.out_dir/'heldout_events.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(('input_file', 'event_entry', 'sample', 'fiducial', 'max_score',
                         'best_direct', 'pass_baseline', 'pass_bdt'))
        for (name, entry), (sample, fold, fiducial, _) in events.items():
            if fold != 'test':
                continue
            key = name, entry
            score, direct = best.get(key, (-1., False))
            writer.writerow((name, entry, sample, int(fiducial), score if key in best else '',
                             int(direct), int(key in baseline),
                             int(score >= threshold and (sample == 'central' or direct))))


if __name__ == '__main__':
    main()
