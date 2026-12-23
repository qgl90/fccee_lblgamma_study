#!/usr/bin/env python3
"""Score one central EDM4hep file in bounded blocks; write sparse event templates."""
import argparse
from collections import Counter
import json
from pathlib import Path
import time

import numpy as np
import uproot
from xgboost import XGBClassifier

from central_loose import Event, _f, analyse_event, build_mc_record, is_c_hadron, load_block, validate_collections
from central_truth_composition import mode
from charged_bdt_pilot import FEATURES, INVARIANT_MASS_POLICY, VETO500_SETTINGS
from charged_fit_regions import COMPONENTS
from charged_mass_templates import MASS_EDGES, top_candidates


def lepton_mode(row, event, mc):
    lep = next((int(m) for r, m in zip(event.assoc_r, event.assoc_m) if r == row['_lep_index']), None)
    if lep is None or abs(mc.pdg[lep]) != row['lepton_flavour']:
        return 'unmatched or fake lepton'
    parent = mc.first_parent(lep)
    b, _ = mc.nearest_b(lep)
    if b is None or parent is None:
        return 'other lepton'
    if is_c_hadron(mc.pdg[parent]):
        return 'cascade charm lepton'
    if parent == b or abs(mc.pdg[parent]) == 15:
        daughters = [p for p, parents in zip(mc.pdg, mc.parents) if b in parents]
        if parent == b:
            return mode(daughters, abs(mc.pdg[lep]))
        return 'B to tau nu' if mode(daughters, 15) == 'tau nu' else 'other tau lepton'
    return 'other lepton'


def process(source, snapshot, block, limit):
    model_dir = snapshot/'model'
    metadata = json.loads((model_dir/'report.json').read_text())
    cfg = json.loads((snapshot/'skim_configuration.json').read_text())
    if (metadata['partner_policy'] != INVARIANT_MASS_POLICY or tuple(metadata['features']) != FEATURES
            or cfg['pi0_partner_policy'] != INVARIANT_MASS_POLICY or cfg['neutral_veto_500'] != VETO500_SETTINGS):
        raise ValueError('skim and frozen BDT policies or features differ')
    if any(str(source) in paths for paths in metadata['split_sources'].values()):
        raise ValueError(f'{source} is not independent of the frozen BDT')
    model = XGBClassifier(n_jobs=1)
    model.load_model(model_dir/'classifier.json')
    score_edges = (0., .5, .9, .97, metadata['threshold'], .988, .9885, .9887, .99, 1.)
    with uproot.open(source) as root:
        entries = root['events'].num_entries
    stop = min(entries, limit) if limit else entries
    if stop <= 0:
        raise ValueError(f'empty input file {source}')
    fit, tail = Counter(), Counter()
    n_top = 0
    started = time.monotonic()
    for first in range(0, stop, block):
        n = min(block, stop-first)
        tree, _, data, ids, version, end = load_block(source, first, n)
        tree.file.close()
        validate_collections(ids)
        if end != first+n:
            raise ValueError(f'{source}: incomplete block [{first},{first+n})')
        rows = []
        for i in range(n):
            ev = Event(first+i, data, i)
            _, candidates, _ = analyse_event(ev, build_mc_record(data, i), cfg)
            for row in candidates:
                if row['pass_same_hemi'] and row['pass_b_proxy']:
                    # Match the feature precision of the archived pilot CSV before scoring.
                    row.update({k: str(_f(row[k])) for k in FEATURES})
                    row['input_file'] = source.name
                    rows.append(row)
        selected = top_candidates(model, rows, source, end)
        n_top += len(selected)
        for entry, (score, row) in selected.items():
            channel = {11: 'e', 13: 'mu'}[row['lepton_flavour']]
            veto = 'pass' if row['pass_neutral_veto_500'] else 'neutral_tag'
            pair = row['mc_pair_class']
            component = COMPONENTS.get(pair, 'other_central')
            im = int(np.searchsorted(MASS_EDGES, float(row['m_corr']), side='right'))-1
            ib = min(len(score_edges)-2, int(np.searchsorted(score_edges, score, side='right'))-1)
            if not (0 <= im < len(MASS_EDGES)-1 and 0 <= ib and 0. <= score <= 1.):
                raise ValueError('invalid mass/score histogram bin')
            fit[channel, veto, component, im, ib] += 1
            if score >= .97:
                i = entry-first
                decay = lepton_mode(row, Event(entry, data, i), build_mc_record(data, i))
                tail[channel, veto, pair, decay, im, ib] += 1
        del data
    if sum(fit.values()) != n_top or sum(tail.values()) != sum(v for k, v in fit.items() if score_edges[k[-1]] >= .97):
        raise ValueError('one-candidate counts do not close')
    return dict(source=str(source), entries=entries, processed=stop, top_candidates=n_top,
                mass_edges_gev=[float(v) if np.isfinite(v) else 'inf' for v in MASS_EDGES], score_edges=score_edges,
                fit_columns=['channel','veto','component','mass_bin','score_bin','events'],
                fit_counts=[[*k,v] for k,v in sorted(fit.items())],
                tail_columns=['channel','veto','photon_class','lepton_decay','mass_bin','score_bin','events'],
                tail_counts=[[*k,v] for k,v in sorted(tail.items())], podio_version=version,
                wall_seconds=time.monotonic()-started)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('snapshot', type=Path)
    parser.add_argument('--block', type=int, default=5000)
    parser.add_argument('--limit', type=int, default=0, help='0 reads the whole file')
    args = parser.parse_args()
    if args.block <= 0 or args.limit < 0:
        parser.error('invalid entry limits')
    result = process(args.source, args.snapshot, args.block, args.limit)
    Path('charged_templates.json').write_text(json.dumps(result, allow_nan=False, separators=(',',':'))+'\n')
    print(f"{result['source']}: {result['processed']}/{result['entries']} events, "
          f"{result['top_candidates']} selected candidates, {result['wall_seconds']:.2f} s")


if __name__=='__main__':
    main()
