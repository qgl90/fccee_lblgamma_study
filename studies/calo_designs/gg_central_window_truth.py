#!/usr/bin/env python3
"""Attach Stage-1 photon ancestry to the frozen central Zbb tight-window candidates."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import shlex
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq
import uproot

from gg_background_decomposition import REPO, classify

SCORE = .9995
REGIONS = {'B0': (5.179, 5.379), 'Bs': (5.267, 5.467), 'union': (5.179, 5.467)}
PAIR_FIELDS = ('gg_photon1_parent_pdg', 'gg_photon2_parent_pdg', 'gg_photon1_matched',
               'gg_photon2_matched', 'gg_photon1_index', 'gg_photon2_index')
COLUMNS = ['kind', 'sample', 'file', 'event', 'score', 'mass_nominal']

TASK = {'zbb_soft': 'zbb_v5_bdt_gg', 'zbb_slice': 'zbb_v5_mva_gg'}


def source_path(kind, sample, filename):
    chunk = Path(filename).stem.removeprefix('chunk_')
    status_path = REPO/f'work/condor_tasks/{TASK[kind]}/stage1/status/{sample}_chunk{chunk}.json'
    status = json.loads(status_path.read_text())
    path = status['staged'][0]
    if status['state'] != 'done' or Path(path).name != filename:
        raise ValueError(f'{status_path}: wrong frozen Stage-1 artifact for {filename}')
    raw = shlex.split(status['command'])[-1]
    return path, '/eos/experiment/' + raw.split('/eos/experiment/', 1)[1]

def join_file(job):
    (path, raw), subset = job
    joined = []
    with uproot.open(path) as f:
        tree = f['events']
        for event, candidates in subset.groupby('event', sort=False):
            a = tree.arrays(['gg_mass', 'event_entry', 'reco_mc_grandparent_pdg', 'reco_mc_index',
                             'reco_mc_pdg', 'reco_mc_parent_index', 'gg_photon1_energy', 'gg_photon2_energy',
                             *PAIR_FIELDS], entry_start=event, entry_stop=event+1, library='ak')
            if len(a) != 1:
                raise ValueError(f'{path}: no tree entry {event}')
            a = a[0]
            masses = np.asarray(a.gg_mass)
            grandparents = a.reco_mc_grandparent_pdg
            used = set()
            for row in candidates.itertuples(index=False):
                hit = np.flatnonzero(masses == row.mass_nominal)
                if len(hit) != 1 or hit[0] in used:
                    raise ValueError(f'{path}: no unique photon pair for {event}, mass {row.mass_nominal}')
                slot = int(hit[0])
                used.add(slot)
                p1, p2, m1, m2, i1, i2 = (int(a[k][slot]) for k in PAIR_FIELDS)
                g1, g2 = (int(grandparents[i]) if 0 <= i < len(grandparents) else 0 for i in (i1, i2))
                joined.append(dict(file=row.file, kind=row.kind, event_entry=int(a.event_entry),
                                   source_edm4hep=raw, reco_indices=[i1, i2],
                                   reco_photon_energies=[float(a[k][slot]) for k in
                                                         ('gg_photon1_energy', 'gg_photon2_energy')],
                                   matched_mc_indices=[int(a.reco_mc_index[i]) for i in (i1, i2)],
                                   matched_mc_pdgs=[int(a.reco_mc_pdg[i]) for i in (i1, i2)],
                                   n_reco_particles=len(a.reco_mc_index),
                                   photon_parent_indices=[int(a.reco_mc_parent_index[i]) for i in (i1, i2)],
                                   candidate_slot=slot, candidates_in_event=len(masses),
                                   mass_gev=row.mass_nominal, score=row.score,
                                   parent_pdgs=[p1, p2], grandparent_pdgs=[g1, g2], matched=[m1, m2]))
    return joined


def tally(rows, soft_weight):
    classes = Counter()
    events = {}
    weights = Counter()
    for r in rows:
        label = r['ancestry_class']
        classes[label] += 1
        weights[label] += soft_weight * (4 if r['kind'] == 'zbb_slice' else 1)
        events.setdefault(label, set()).add((r['kind'], r['file'], r['event_entry']))
    return dict(candidate_rows=len(rows), selected_events=len(set().union(*events.values())),
                model_candidates=sum(weights.values()), classes={
                    c: dict(raw_candidates=n, unique_events=len(events[c]), model_candidates=weights[c])
                    for c, n in classes.most_common()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference', type=Path, default=REPO/'docs/data/gg_sm_reach_20261212.json')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--max-files', type=int, help='bounded join validation only; omit for publication')
    args = p.parse_args()
    inputs = json.loads(args.reference.read_text())['inputs']
    cache = inputs['cands']
    lo, hi = REGIONS['union']
    d = pq.read_table(cache, columns=COLUMNS, filters=[('sample', '=', 'zbb'), ('score', '>', SCORE),
                                                       ('mass_nominal', '>=', lo), ('mass_nominal', '<=', hi)]).to_pandas()
    groups = list(d.groupby(['kind', 'sample', 'file'], sort=False))[:args.max_files]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = [r for result in pool.map(join_file, [(source_path(*k), g) for k, g in groups]) for r in result]
    if not rows or len(rows) != sum(len(g) for _,g in groups):
        raise ValueError('incomplete ancestry join')
    p1, p2 = np.asarray([r['parent_pdgs'] for r in rows]).T
    g1, g2 = np.asarray([r['grandparent_pdgs'] for r in rows]).T
    m1, m2 = np.asarray([r['matched'] for r in rows]).T
    for r, label in zip(rows, classify(p1, p2, m1, m2, g1, g2)):
        r['ancestry_class'] = str(label)
    regions = {name: tally([r for r in rows if low <= r['mass_gev'] <= high], inputs['zbb_weight_per_candidate'])
               for name, (low, high) in REGIONS.items()}
    out = dict(cache=cache, model=inputs['meta']['model'], score_min=SCORE, bounds_gev=REGIONS,
               partial=args.max_files is not None, joined_source_files=len(groups), pre_veto=True,
               interpretation='Ancestry classes are not exclusive B decay identifications; the frozen fit applied a factorized veto.',
               regions=regions, rows=rows)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out/'central_window_truth.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    classes = regions['union']['classes']
    labels = list(reversed(classes))
    fig, ax = plt.subplots(figsize=(7, 3.2), layout='constrained')
    bars = ax.barh([c.replace('_', ' ') for c in labels], [classes[c]['raw_candidates'] for c in labels])
    ax.bar_label(bars, padding=3)
    ax.margins(x=.14)
    ax.set_xlabel('Raw candidates (before veto)')
    ax.set_title(f'Central Z→bb̄ • {lo:.3f}–{hi:.3f} GeV • all-flavour BDT > {SCORE}')
    fig.savefig(args.out/'central_window_truth.png', dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    main()
