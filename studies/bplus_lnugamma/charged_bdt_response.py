#!/usr/bin/env python3
"""Measure conditional photon-energy response after the frozen charged-channel BDT."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from xgboost import XGBClassifier

from charged_bdt_pilot import FEATURES, get_table
from central_loose_report import count

EDGES = (1., 1.5, 2., 2.65)
CATEGORIES = ('not_selected', 'selected_no_solution', 'underflow', '1–1.5', '1.5–2', '2–2.65', 'overflow')


def ebin(energy):
    return int(np.searchsorted(EDGES, energy, side='right'))


def response(input_path, ledger, truth, model):
    source, n, table = get_table(input_path)
    name = Path(source).name
    test = {count(r['event_entry']): r for r in ledger if r['input_file'] == name and r['fiducial'] == '1'}
    chosen = {}
    candidates = [r for r in table if count(r['event_entry']) in test and all(float(r[k]) for k in ('pass_same_hemi', 'pass_b_proxy'))]
    if candidates:
        x = np.asarray([[float(r[k]) if r[k] else np.nan for k in FEATURES] for r in candidates], np.float32)
        x[~np.isfinite(x)] = np.nan
        for r, score in zip(candidates, model.predict_proba(x)[:, 1]):
            entry = count(r['event_entry'])
            if entry not in chosen or score > chosen[entry][0]:
                chosen[entry] = float(score), r
    matrix = np.zeros((3, len(CATEGORIES)), dtype=int)
    selected = []
    for entry, r in test.items():
        eg = truth[name, entry]
        if entry >= n or ebin(eg) not in (1, 2, 3):
            raise ValueError(f'invalid fiducial truth entry {name}:{entry}')
        if entry in chosen and not np.isclose(chosen[entry][0], float(r['max_score']), rtol=0, atol=1e-7):
            raise ValueError(f'frozen score not reproduced at {name}:{entry}')
        col = 0
        if r['pass_bdt'] == '1':
            cand = chosen[entry][1]
            selected.append(dict(source=source, **cand))
            # Use the larger reconstructed Eγ* root, no truth choice of the root.
            col = 2 + ebin(float(cand['e_gamma_star_max'])) if float(cand['hybrid_n_roots']) else 1
        matrix[ebin(eg)-1, col] += 1
    if matrix.sum() != len(test) or matrix[:,1:].sum() != sum(r['pass_bdt']=='1' for r in test.values()):
        raise ValueError('response did not close signal denominators')
    return dict(counts=matrix.tolist(), denominator_by_truth_bin=matrix.sum(axis=1).tolist(),
                selected_rows=selected)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--signal', nargs=2, type=Path, required=True)
    p.add_argument('--truth', type=Path, required=True)
    p.add_argument('--model-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a=p.parse_args()
    with (a.model_dir/'heldout_events.csv').open() as f:
        ledger = list(csv.DictReader(f))
    with a.truth.open() as f:
        truth = {(Path(r['input_file']).name,count(r['event_entry'])):float(r['egamma_star']) for r in csv.DictReader(f)}
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir/'classifier.json')
    result = {s:response(d, ledger, truth, model) for s,d in zip(('e','mu'),a.signal)}
    result.update(edges_gev=EDGES, reconstructed_categories=CATEGORIES,
                  note='Signal-only PHSP held-out response. Largest reconstructed Eγ* root. Missing correct candidate includes misassignment. No truth in the scores or in the reconstructed root choice. Not a differential measurement projection.')
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
