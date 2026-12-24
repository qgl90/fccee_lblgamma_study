#!/usr/bin/env python3
"""Score one truth-filtered Z->bb Stage-1 file with the frozen all-flavour BDT.

The output keeps every reconstructed gamma-gamma candidate, its score and the
Stage-1 truth ancestry fields.  The truth filter itself is never used in the
selection; it only reduced which generated events were passed to Delphes.
"""
import argparse
import json
from collections import Counter
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd
import uproot
import xgboost as xgb

from gg_background_decomposition import classify

REPO = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--stage1', type=Path, required=True)
    ap.add_argument('--model', type=Path, required=True)
    ap.add_argument('--job', required=True)
    ap.add_argument('--out-dir', type=Path, required=True)
    args = ap.parse_args()

    summary = json.loads((args.model / 'training_summary.json').read_text())
    features = summary['features']
    booster = xgb.Booster(params={'nthread': 1})
    booster.load_model(str(args.model / 'model.json'))

    cols = list(dict.fromkeys(features + [
        'input_entry', 'gg_mass', 'gg_photon1_energy', 'gg_photon2_energy',
        'gg_photon1_index', 'gg_photon2_index',
        'gg_photon1_parent_pdg', 'gg_photon2_parent_pdg',
        'gg_photon1_matched', 'gg_photon2_matched',
        'reco_mc_grandparent_pdg',
    ]))
    with uproot.open(args.stage1) as f:
        n_events = int(f['eventsProcessed'].member('fVal'))
        a = f['events'].arrays(cols, library='ak')

    counts = ak.to_numpy(ak.num(a['gg_mass'], axis=1)).astype(int)
    n_candidates = int(counts.sum())
    if n_candidates:
        X = np.column_stack([
            ak.to_numpy(ak.flatten(a[c], axis=1)).astype(np.float32) for c in features
        ])
        X[~np.isfinite(X)] = -999.0
        scores = booster.predict(xgb.DMatrix(X, nthread=1)).astype(float)
    else:
        scores = np.empty(0)

    # Flatten event-level ancestry into candidate rows.
    rows = []
    p1 = ak.to_numpy(ak.flatten(a['gg_photon1_parent_pdg'], axis=1)).astype(int)
    p2 = ak.to_numpy(ak.flatten(a['gg_photon2_parent_pdg'], axis=1)).astype(int)
    m1 = ak.to_numpy(ak.flatten(a['gg_photon1_matched'], axis=1)).astype(int)
    m2 = ak.to_numpy(ak.flatten(a['gg_photon2_matched'], axis=1)).astype(int)
    i1_all = ak.to_list(a['gg_photon1_index'])
    i2_all = ak.to_list(a['gg_photon2_index'])
    gp_all = ak.to_list(a['reco_mc_grandparent_pdg'])
    g1 = np.zeros(n_candidates, dtype=int)
    g2 = np.zeros(n_candidates, dtype=int)
    off = 0
    for ev, (k, gp) in enumerate(zip(counts, gp_all)):
        for slot in range(int(k)):
            for idx, out in ((i1_all[ev][slot], g1), (i2_all[ev][slot], g2)):
                out[off] = int(gp[int(idx)]) if 0 <= int(idx) < len(gp) else 0
            off += 1
    classes = classify(p1, p2, m1, m2, g1, g2)
    entries = np.repeat(ak.to_numpy(a['input_entry']).astype(int), counts)
    slots = np.concatenate([np.arange(int(k), dtype=int) for k in counts]) if n_candidates else np.empty(0, dtype=int)
    masses = ak.to_numpy(ak.flatten(a['gg_mass'], axis=1)).astype(float)
    e1 = ak.to_numpy(ak.flatten(a['gg_photon1_energy'], axis=1)).astype(float)
    e2 = ak.to_numpy(ak.flatten(a['gg_photon2_energy'], axis=1)).astype(float)
    rows = pd.DataFrame({
        'job': args.job, 'input_entry': entries, 'candidate_slot': slots,
        'mass_gev': masses, 'score': scores,
        'photon1_energy': e1, 'photon2_energy': e2,
        'parent1_pdg': p1, 'parent2_pdg': p2,
        'grandparent1_pdg': g1, 'grandparent2_pdg': g2,
        'matched1': m1, 'matched2': m2, 'ancestry_class': list(map(str, classes)),
    })

    cuts = [0.4, 0.999, 0.9995, 0.9998, 0.9999, 0.99995]
    cut_counts = {str(c): int((scores > c).sum()) for c in cuts}
    class_by_cut = {
        str(c): dict(Counter(rows.loc[rows.score > c, 'ancestry_class'])) for c in (0.4, 0.9995)
    }
    out = {
        'schema_version': 1, 'name': 'gg_zbb_filtered_score', 'job': args.job,
        'stage1': str(args.stage1), 'model': str(args.model),
        'events_processed': n_events,
        'events_with_candidates': int(sum(k > 0 for k in counts)),
        'candidates': n_candidates,
        'cuts': cut_counts,
        'truth_classes_above_cut': class_by_cut,
        'score_min': float(scores.min()) if n_candidates else None,
        'score_max': float(scores.max()) if n_candidates else None,
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows.to_parquet(args.out_dir / 'candidates.parquet', index=False)
    (args.out_dir / 'score_summary.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps(out))


if __name__ == '__main__':
    main()
