#!/usr/bin/env python3
"""Evaluate a frozen corrected-mass BDT and 500 MeV veto on fresh signal PHSP."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest
from xgboost import XGBClassifier

from charged_bdt_pilot import FEATURES, INVARIANT_MASS_POLICY, VETO500_SETTINGS, get_table
from central_loose_report import count


def check(path, truth, metadata, model):
    source, n, rows = get_table(path, policy=INVARIANT_MASS_POLICY)
    if source in metadata['signal_sources']:
        raise ValueError(f'{source}: reuses BDT training or calibration signal')
    name = Path(source).name
    events = {entry: truth[(name, entry)] for entry in range(n)}
    fiducial = {entry: b for entry, (energy, b) in events.items() if energy > 1.}

    def direct(r):
        entry = count(r['event_entry'])
        return (entry in fiducial and r['mc_pair_class'] == 'same_B_direct_photon'
                and r['mc_lepton_origin'] == 'b_hadron'
                and count(r['mc_lepton_b_ancestor_index']) == fiducial[entry])

    loose, loose_veto, best = set(), set(), {}
    candidates = []
    for r in rows:
        entry = count(r['event_entry'])
        if entry >= n or r['input_file'] != name:
            raise ValueError(f'{source}: candidate provenance mismatch')
        if float(r['pass_all']) and direct(r):
            loose.add(entry)
            if float(r['pass_neutral_veto_500']):
                loose_veto.add(entry)
        if float(r['pass_same_hemi']) and float(r['pass_b_proxy']):
            candidates.append(r)
    if candidates:
        x = np.asarray([[float(r[k]) if r[k] else np.nan for k in FEATURES] for r in candidates], np.float32)
        x[~np.isfinite(x)] = np.nan
        for r, score in zip(candidates, model.predict_proba(x)[:, 1]):
            entry = count(r['event_entry'])
            if entry not in best or score > best[entry][0]:
                best[entry] = score, r
    selected = [dict(source=source, bdt_score=float(score), **r) for score, r in best.values()
                if score >= metadata['threshold'] and direct(r)]
    retained = sum(count(r['pass_neutral_veto_500']) for r in selected)
    loss = len(selected)-retained
    return dict(input=source, generated=n, fiducial=len(fiducial), loose=len(loose), loose_veto500=len(loose_veto),
                bdt=len(selected), bdt_veto500=retained,
                mistag_upper90=binomtest(loss,len(selected),alternative='less').proportion_ci(.90).high if selected else None,
                selected_rows=selected)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--signal', nargs=2, type=Path, required=True, metavar=('ELECTRON', 'MUON'))
    p.add_argument('--truth', type=Path, required=True)
    p.add_argument('--model-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    metadata = json.loads((a.model_dir/'report.json').read_text())
    if (metadata['partner_policy'], tuple(metadata['features'])) != (INVARIANT_MASS_POLICY, FEATURES):
        p.error('requires a corrected-mass classifier with matching feature order')
    truth = {}
    with a.truth.open() as f:
        for r in csv.DictReader(f):
            key = Path(r['input_file']).name,count(r['event_entry'])
            if key in truth:
                raise ValueError('more than one forced chain per event')
            truth[key] = float(r['egamma_star']),count(r['b_index'])
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir/'classifier.json')
    result = {s: check(path,truth,metadata,model) for s,path in zip(('e','mu'),a.signal)}
    result.update(veto_config=VETO500_SETTINGS, bdt_threshold=metadata['threshold'],
                  note='Independent forced PHSP; fiducial Eγ* > 1 GeV. The veto is applied to the same highest-score candidate, with no promotion of a second candidate. Truth is used only after scoring.')
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
