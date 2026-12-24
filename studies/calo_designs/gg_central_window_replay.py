#!/usr/bin/env python3
"""Replay tight-window candidates against original Zbb EDM4hep truth records."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path

import numpy as np
import sys
import uproot

MC = 'Particle/Particle.'

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'mva'))
from entry_map import CentralIndex
RECO = 'ReconstructedParticles/ReconstructedParticles.'
PARENT = 'Particle#0/Particle#0.index'
ASSOC_RECO = 'MCRecoAssociations#0/MCRecoAssociations#0.index'
ASSOC_MC = 'MCRecoAssociations#1/MCRecoAssociations#1.index'
FIELDS = [RECO+'energy', PARENT, ASSOC_RECO, ASSOC_MC, *(MC+f for f in
          ('PDG', 'generatorStatus', 'parents_begin', 'parents_end', 'momentum.x',
           'momentum.y', 'momentum.z', 'mass'))]


def replay_file(job):
    path, rows = job
    with uproot.open(path) as f:
        tree = f['events']
        index = CentralIndex(tree)
        result = []
        for row in rows:
            j = int(np.argmax(row['reco_photon_energies']))
            entry = index.find(row['n_reco_particles'], row['reco_indices'][j],
                               row['reco_photon_energies'][j], row['matched_mc_indices'][j])
            if entry < 0:
                raise ValueError(f'{path}: cannot recover true input entry for {row["event_entry"]}: {index.stats}')
            result.append(replay_one(tree, entry, row))
        return result


def replay_one(tree, entry, row):
    a = tree.arrays(FIELDS, entry_start=entry, entry_stop=entry+1, how=dict)
    if len(a[RECO+'energy']) != 1:
        raise ValueError(f'{tree.file.file_path}: no entry {entry}')
    a = {k: np.asarray(v[0]) for k,v in a.items()}
    ids = a[MC+'PDG']
    status = a[MC+'generatorStatus']
    parents = [a[PARENT][i:j] for i,j in zip(a[MC+'parents_begin'],a[MC+'parents_end'])]
    daughters = defaultdict(list)
    for i, ps in enumerate(parents):
        for p in ps:
            daughters[p].append(i)
    p2 = sum(a[MC+'momentum.'+axis].astype(float)**2 for axis in 'xyz')
    energy = np.sqrt(p2 + a[MC+'mass'].astype(float)**2)
    assoc = a[ASSOC_MC]
    raw_links = []
    for ri, value, known in zip(row['reco_indices'], row['reco_photon_energies'], row['matched_mc_indices']):
        if not np.isclose(a[RECO+'energy'][ri], value, rtol=2e-6, atol=1e-6):
            raise ValueError(f'{tree.file.file_path}:{entry} reco energy does not reproduce stage 1')
        linked = assoc[a[ASSOC_RECO] == ri]
        if known >= 0 and (linked.tolist() != [known] or status[known] != 1):
            raise ValueError(f'{tree.file.file_path}:{entry} Stage-1 association does not reproduce')
        raw_links.append([dict(index=int(i), pdg=int(ids[i]), status=int(status[i]),
                               energy_gev=float(energy[i]), reco_association_multiplicity=int(np.count_nonzero(assoc==i)))
                          for i in linked])
    bs = []
    for i in sorted(set(row['photon_parent_indices'])):
        if i < 0 or abs(ids[i]) not in {511, 521, 531, 541, 5122, 5132, 5232, 5332}:
            continue
        children = daughters[i]
        bs.append(dict(index=i, pdg=int(ids[i]), daughter_pdgs=sorted(int(ids[j]) for j in children),
                       n_selected_direct_photons=sum(
                           p == i and is_photon for p, is_photon in zip(row['photon_parent_indices'], row['matched']))))
    return dict(**row, input_entry=entry, raw_links=raw_links, direct_b_decays=bs)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('candidates', type=Path)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--max-files', type=int)
    p.add_argument('--workers', type=int, default=12)
    p.add_argument('--cache-dir', type=Path, help='persist each validated source-file replay for this candidate list')
    args = p.parse_args()
    raw = args.candidates.read_bytes()
    record = json.loads(raw)
    cache = args.cache_dir/hashlib.sha256(raw).hexdigest() if args.cache_dir else None
    if cache is not None:
        cache.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(list)
    for r in record['rows']:
        groups[r['source_edm4hep']].append(r)
    jobs = list(groups.items())[:args.max_files]
    results = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pending = {}
        for path, candidates in jobs:
            saved = cache/Path(path).name if cache is not None else None
            if saved is not None and saved.is_file():
                results[path] = json.loads(saved.read_text())
            else:
                pending[pool.submit(replay_file, (path, candidates))] = (path, saved)
        for future in as_completed(pending):
            path, saved = pending[future]
            result = future.result()
            if saved is not None:
                temp = saved.with_suffix('.tmp')
                temp.write_text(json.dumps(result, allow_nan=False))
                temp.replace(saved)
            results[path] = result
            if len(results) % 20 == 0:
                print(f'{len(results)}/{len(jobs)} central files verified', flush=True)
    rows = [r for path, _ in jobs for r in results[path]]
    counts = defaultdict(Counter)
    for r in rows:
        tag = r['ancestry_class']
        if not r['direct_b_decays']:
            counts[tag]['no direct B photon parent'] += 1
        for d in r['direct_b_decays']:
            counts[tag][f"{abs(d['pdg'])} -> {' '.join(map(str, sorted(map(abs,d['daughter_pdgs']))))}"] += 1
        for matched, links in zip(r['matched'],r['raw_links']):
            if matched:
                continue
            if not links:
                reason = 'no association'
            elif len(links) > 1:
                reason = 'several associations'
            elif links[0]['reco_association_multiplicity'] > 1:
                reason = 'shared generator particle'
            elif links[0]['status'] != 1:
                reason = 'not stable'
            else:
                reason = f"associated to PDG {abs(links[0]['pdg'])}"
            counts[tag]['unmatched photon: '+reason] += 1
    args.out.write_text(json.dumps(dict(rows=rows, partial=record['partial'] or args.max_files is not None,
                                        counts=counts), indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
