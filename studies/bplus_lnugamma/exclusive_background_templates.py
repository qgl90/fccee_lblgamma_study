#!/usr/bin/env python3
"""Build high-statistics B+ semileptonic background templates.

Inputs are the per-chunk candidate tables produced by central_loose.py.  The
output uses the native signal mass/score binning.  Expected yields use
N(B+) = 2 N_Z B(Z->bb) f_u and the PDG lepton-summed BF under the forced
e/mu 1:1 proposal.  The D0 and D*0 samples are kept separate.
"""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from xgboost import XGBClassifier

MODES = dict(
    bplus2pi0lnu=dict(label='pi0', bf=7.80e-5, generated=50000, pdg='S041.417'),
    bplus2etalnu=dict(label='eta', bf=3.5e-5, generated=50000, pdg='S041.327'),
    bplus2d0lnu=dict(label='D0', bf=2.21e-2, generated=100000, pdg='S041.145'),
    bplus2dst0lnu=dict(label='Dst0', bf=5.53e-2, generated=100000, pdg='S041.146'),
)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--candidate-root', type=Path, default=Path('outputs/studies/bplus_lnugamma/background_current_selection_highstat'))
    p.add_argument('--signal-input', type=Path, default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json'))
    p.add_argument('--model-dir', type=Path, default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/model'))
    p.add_argument('--n-z', type=float, default=6.0e12)
    p.add_argument('--b-zbb', type=float, default=0.15)
    p.add_argument('--f-u', type=float, default=0.4)
    p.add_argument('--out', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_highstat_templates_20261224.json'))
    a = p.parse_args()
    sig = json.loads(a.signal_input.read_text())
    st = sig['signal_templates']
    mass_edges = st['mass_edges_gev']
    score_edges = st['score_edges']
    threshold = st['bdt_threshold']
    meta = json.loads((a.model_dir / 'report.json').read_text())
    features = meta['features']
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir / 'classifier.json')
    n_bu = 2 * a.n_z * a.b_zbb * a.f_u
    out = dict(mass_edges_gev=mass_edges, score_edges=score_edges, bdt_threshold=threshold,
               n_bu=n_bu, normalisation='N_Bu * BF * n_bin / generated; forced e/mu 1:1 proposal',
               note='Expected yields under the equal-flavour proposal; raw counts are kept for the finite-MC check.',
               samples={})
    for name, info in MODES.items():
        chunks = sorted((a.candidate_root / name).glob('*/candidates.csv'))
        if not chunks:
            raise SystemExit(f'no candidate tables for {name}')
        best = {}
        for path in chunks:
            # As charged_mass_templates.top_candidates: rank after hemisphere and B proxy only, one candidate per event.
            rows = [r for r in csv.DictReader(open(path)) if float(r['pass_same_hemi'] or 0) and float(r['pass_b_proxy'] or 0)]
            if not rows:
                continue
            x = np.asarray([[float(r[k]) if r[k] else np.nan for k in features] for r in rows], np.float32)
            x[~np.isfinite(x)] = np.nan
            scores = model.predict_proba(x)[:, 1]
            for r, score in zip(rows, scores):
                region = 'pass' if float(r['pass_neutral_veto_500'] or 0) == 1 else 'neutral_tag'
                key = (r['input_file'], r['event_entry'])
                if key not in best or score > best[key][0]:
                    best[key] = (float(score), r['lepton_flavour'], float(r['m_corr']), region)
        mass_bins = np.asarray([x if x != 'inf' else np.inf for x in mass_edges], float)
        score_bins = np.asarray(score_edges, float)
        shape = {fl: {reg: np.zeros((len(mass_edges) - 1, len(score_edges) - 1), dtype=np.int64)
                      for reg in ('pass', 'neutral_tag')} for fl in ('11.0', '13.0')}
        for score, fl, m, region in best.values():
            if fl not in shape or not np.isfinite(m):
                continue
            mi = np.searchsorted(mass_bins, m, side='right') - 1
            bi = np.searchsorted(score_bins, score, side='right') - 1
            mi = min(max(mi, 0), len(mass_edges) - 2)
            bi = min(max(bi, 0), len(score_edges) - 2)
            shape[fl][region][mi, bi] += 1
        sample = dict(label=info['label'], bf=info['bf'], pdg_id=info['pdg'], generated=info['generated'],
                      chunks=len(chunks), selected_events=len(best), templates={})
        for fl, label in (('11.0', 'e'), ('13.0', 'mu')):
            sample['templates'][label] = {}
            for region in ('pass', 'neutral_tag'):
                counts = shape[fl][region]
                expected = counts * n_bu * info['bf'] / info['generated']
                sample['templates'][label][region] = dict(counts=counts.tolist(),
                                                          expected=expected.tolist(),
                                                          total=int(counts.sum()))
        out['samples'][name] = sample
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: dict(selected=v['selected_events'],
                              pass_e=v['templates']['e']['pass']['total'],
                              pass_mu=v['templates']['mu']['pass']['total'],
                              neutral_e=v['templates']['e']['neutral_tag']['total'],
                              neutral_mu=v['templates']['mu']['neutral_tag']['total'])
                      for k, v in out['samples'].items()}, indent=2))


if __name__ == '__main__':
    main()
