#!/usr/bin/env python3
"""Rank new central loose candidates with the frozen BDT and add signal rows."""
import argparse
import csv
import json
from pathlib import Path

from xgboost import XGBClassifier

from charged_mass_templates import top_candidates
from central_loose_report import count

COLUMNS = ('input_file','event_entry','candidate_slot','candidates_in_event','channel',
           'component','bdt_score','m_vis','m_corr','hybrid_n_roots',
           'pass_neutral_veto_500','mc_pair_class')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True,
                   help='directory containing <stem>/candidates.csv and summary.json')
    p.add_argument('--model-dir', type=Path, required=True)
    p.add_argument('--signal', type=Path, required=True,
                   help='existing candidate_templates.csv with independent signal rows')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir/'classifier.json')
    out, seen = [], set()
    for d in sorted(a.root.iterdir()):
        cand, summary = d/'candidates.csv', d/'summary.json'
        if not cand.exists() or not summary.exists():
            continue
        meta = json.loads(summary.read_text())['manifest']['input']
        source = Path(meta['path'])
        n = int(meta['events_read'])
        rows = list(csv.DictReader(cand.open()))
        best = top_candidates(model, rows, source, n)
        for entry, (score, row) in best.items():
            key = (source.name, count(row['event_entry']))
            if key in seen:
                raise ValueError(f'duplicate event {key}')
            seen.add(key)
            out.append(dict(input_file=source.name, event_entry=row['event_entry'],
                            candidate_slot=row['candidate_slot'],
                            candidates_in_event=row['candidates_in_event'],
                            channel={11:'e',13:'mu'}[count(row['lepton_flavour'])],
                            component='central', bdt_score=score,
                            m_vis=row['m_vis'], m_corr=row['m_corr'],
                            hybrid_n_roots=row['hybrid_n_roots'],
                            pass_neutral_veto_500=row['pass_neutral_veto_500'],
                            mc_pair_class=row['mc_pair_class']))
        del rows
    # Reuse the independent forced-signal rows; central rows come only from the
    # new disjoint files, never from the previous pilot.
    with a.signal.open() as stream:
        for row in csv.DictReader(stream):
            if row['component'] == 'signal_fiducial_direct':
                out.append({k: row[k] for k in COLUMNS})
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(out)
    print(f'{len(out)} ranked candidates from {len(seen)} new central events')


if __name__ == '__main__':
    main()
