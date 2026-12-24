#!/usr/bin/env python3
"""Characterize truth neutrinos after the existing observable inclusive selection."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import tarfile

import numpy as np
import uproot

from central_loose import is_b_hadron, is_c_hadron

PREFIX = 'Particle/Particle.'
BRANCHES = (*(PREFIX+x for x in ('PDG', 'generatorStatus', 'parents_begin', 'parents_end',
                                'momentum.x', 'momentum.y', 'momentum.z')), 'Particle#0/Particle#0.index')


def nearest_b(i, ps, pdg):
    # Start from the closest b hadron, not an excited precursor.
    queue, seen = list(ps[i]), {i}
    for p in queue:
        if p in seen:
            continue
        seen.add(p)
        if is_b_hadron(pdg[p]):
            return p
        queue.extend(ps[p])
    return None


def audit(archive, source, hist):
    def point(label, x):
        hist[label][x] += 1

    pairs = defaultdict(list)
    with tarfile.open(archive, 'r:gz') as a:
        def rows(file):
            return csv.DictReader(a.extractfile(f'./{file}.csv').read().decode().splitlines())
        for row in rows('candidates'):
            if float(row['pass_all']):
                entry = int(float(row['event_entry']))
                ancestor = row['mc_lepton_b_ancestor_index']
                pairs[entry].append(int(float(ancestor)) if ancestor else None)
        missing = {int(float(row['event_entry'])): float(row['e_miss']) for row in rows('events')
                   if int(float(row['event_entry'])) in pairs}
    if len(missing) != len(pairs):
        raise ValueError(f'{archive}: selected candidates have no event record')
    if not pairs:
        return [], []
    entries = sorted(pairs)
    with uproot.open(source) as f:
        tree = f['events']
        raw = tree.arrays(BRANCHES, entry_stop=entries[-1]+1, how=tuple)
    en, diff = [], []
    for entry, (pdg, status, begin, end, px, py, pz, links) in zip(entries, zip(*(v[entries].to_list() for v in raw))):
        parents = [links[b:e] for b,e in zip(begin,end)]
        neutrinos = [i for i,(p,s) in enumerate(zip(pdg,status)) if abs(p) in (12,14,16) and s==1]
        point('event_truth_neutrino_multiplicity', len(neutrinos))
        anc = [nearest_b(i,parents,pdg) for i in neutrinos]
        for i in neutrinos:
            p = pdg[parents[i][0]] if parents[i] else 0
            origin = 'b_hadron' if is_b_hadron(p) else 'c_hadron' if is_c_hadron(p) else 'tau' if abs(p)==15 else 'other'
            point('neutrino_immediate_parent_class', origin)
        for b in pairs[entry]:
            point('selected_pair_neutrinos_matching_lepton_B', sum(a is not None and a==b for a in anc))
            point('selected_pair_neutrinos_from_other_B', sum(a is not None and a!=b for a in anc))
            point('selected_pair_neutrinos_with_no_B', anc.count(None))
        energy = sum(np.linalg.norm((px[i],py[i],pz[i])) for i in neutrinos)
        en.append(float(energy))
        diff.append(float(missing[entry]-energy))
    return en, diff


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('jobs', type=Path)
    p.add_argument('archive_root', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a=p.parse_args()
    hist=defaultdict(Counter)
    energies, deltas = [], []
    for line in a.jobs.read_text().splitlines():
        job=json.loads(line)
        en, diff=audit(a.archive_root/job['id']/'central_loose.tar.gz', job['meta']['source'], hist)
        energies.extend(en)
        deltas.extend(diff)
    def quantiles(x):
        return dict(zip(('p16','median','p84'), np.quantile(x, (.16,.5,.84)).tolist())) if x else None
    result=dict(selected_events=len(energies), categories=hist, truth_neutrino_energy_gev=quantiles(energies),
                reconstructed_missing_energy_minus_truth_neutrinos_gev=quantiles(deltas),
                caveat='Truth is attached after selection. Neutrino count is per unique event; lepton-B association is per selected pair.')
    a.out.write_text(json.dumps(result, indent=2)+'\n')


if __name__=='__main__':
    main()
