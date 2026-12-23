#!/usr/bin/env python3
"""Diagnose the forced-production priorities using selected central loose pairs."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import tarfile

import numpy as np
import uproot

from central_loose import is_b_hadron, is_c_hadron
from central_missing_truth import PREFIX, nearest_b

PDG, STATUS, BEGIN, END, CHARGE = (PREFIX+x for x in ('PDG', 'generatorStatus', 'parents_begin', 'parents_end', 'charge'))
LINK = 'Particle#0/Particle#0.index'
RECO = 'MCRecoAssociations#0/MCRecoAssociations#0.index'
SIM = 'MCRecoAssociations#1/MCRecoAssociations#1.index'
FIELDS = [PDG, STATUS, BEGIN, END, CHARGE, LINK, RECO, SIM]


def mode(daughters, lepton):
    """Classify exact record daughter patterns, not generator branching fractions."""
    products = list(sorted(abs(p) for p in daughters))
    if lepton not in (11, 13, 15) or lepton not in products or lepton+1 not in products:
        return 'other or cascade at B vertex'
    products.remove(lepton)
    products.remove(lepton+1)
    if not products:
        return 'tau nu' if lepton == 15 else 'lnu without hadrons'
    if len(products) == 1:
        labels = {22:'lnu gamma', 111:'pi0 lnu', 221:'eta lnu', 113:'rho lnu', 213:'rho lnu',
                  223:'omega lnu', 211:'pi charged lnu', 411:'D lnu', 421:'D lnu', 431:'D lnu',
                  413:'D* lnu', 423:'D* lnu', 433:'D* lnu'}
        if products[0] in labels:
            return labels[products[0]]
    if any(is_c_hadron(p) or p == 4 for p in products):
        return 'excited / multibody charm lnu'
    return 'other charmless lnu'


def csv_int(value):
    return int(float(value))


def analyze_job(job, archive_root):
    selected = defaultdict(list)
    scratch = archive_root/job['id']/'central_loose.tar.gz'
    with tarfile.open(scratch, 'r:gz') as a:
        raw = a.extractfile('./candidates.csv').read().decode()
        for row in csv.DictReader(raw.splitlines()):
            if float(row['pass_all']):
                selected[csv_int(row['event_entry'])].append(row)
    if not selected:
        return []
    entries = sorted(selected)
    path = job['meta']['source']
    with uproot.open(path) as f:
        block = {k:v[entries].to_list() for k,v in f['events'].arrays(FIELDS, entry_stop=entries[-1]+1, how=dict).items()}
    output = []
    for i, entry in enumerate(entries):
        pdg, status, begin, end, charge, links, rc, mc = (block[k][i] for k in FIELDS)
        parents = [links[a:b] for a,b in zip(begin,end)]
        daughters = defaultdict(list)
        for d, ps in enumerate(parents):
            for p in ps:
                daughters[p].append(pdg[d])
        assoc = {}
        for r, m in zip(rc, mc):
            assoc.setdefault(r,m)  # mirrors central_loose's diagnostic association
        other_stable = [(j, 'neutrino' if abs(p) in (12,14,16) else 'photon' if p==22
                         else 'charged' if charge[j] else 'other_neutral', nearest_b(j, parents, pdg))
                        for j,p in enumerate(pdg) if status[j]==1]
        for row in selected[entry]:
            ml = assoc.get(csv_int(row['lepton_rp_index']))
            mg = assoc.get(csv_int(row['photon_rp_index']))
            for truth, prefix in ((ml, 'lepton'), (mg, 'photon')):
                stored = row[f'mc_{prefix}_pdg']
                if (pdg[truth] if truth is not None else None) != (csv_int(stored) if stored else None):
                    raise ValueError(f'{path}:{entry}: {prefix} association does not reproduce selected tuple')
            lp = parents[ml][0] if ml is not None and parents[ml] else None
            gp = parents[mg][0] if mg is not None and parents[mg] else None
            lb = nearest_b(ml, parents, pdg) if ml is not None else None
            stored_b = row['mc_lepton_b_ancestor_index']
            if lb != (csv_int(stored_b) if stored_b else None):
                raise ValueError(f'{path}:{entry}: lepton B identity mismatch')
            p = abs(pdg[ml]) if ml is not None else 0
            if lp == lb and lp is not None:
                group = mode(daughters[lb], p)
            elif lp is not None and is_c_hadron(pdg[lp]):
                group = 'cascade charm lepton'
            elif lp is not None and abs(pdg[lp]) == 15:
                group = 'B to tau nu' if lb is not None and mode(daughters[lb], 15) == 'tau nu' else 'other tau lepton'
            else:
                group = 'other lepton or misidentification'
            count = Counter()
            for particle, typ, ancestor in other_stable:
                if particle != ml and particle != mg:
                    chain = 'no_B' if ancestor is None else 'lepton_B' if ancestor==lb else 'other_B'
                    count[f'{chain}:{typ}'] += 1
            output.append(dict(source=path, event_entry=entry, candidate_slot=csv_int(row['candidate_slot']),
                               candidates_in_event=csv_int(row['candidates_in_event']), lepton_group=group,
                               photon_group=row['mc_photon_origin'], original_pair_class=row['mc_pair_class'],
                               lepton_parent_pdg=pdg[lp] if lp is not None else None,
                               lepton_parent_daughters=daughters[lp] if lp is not None else [],
                               photon_parent_pdg=pdg[gp] if gp is not None else None,
                               lepton_B_pdg=pdg[lb] if lb is not None else None,
                               lepton_B_daughters=daughters[lb] if lb is not None else [],
                               additional_stable_by_ancestor=count))
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('jobs', type=Path)
    p.add_argument('archive_root', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    jobs = [json.loads(ln) for ln in a.jobs.read_text().splitlines()]
    rows = [row for j in jobs for row in analyze_job(j, a.archive_root)]
    ids = {(r['source'],r['event_entry'],r['candidate_slot']) for r in rows}
    if len(ids)!=len(rows):
        raise ValueError('duplicate candidates in diagnostic archives')
    combinations = Counter((r['lepton_group'], r['photon_group']) for r in rows)
    activity = sorted({k for r in rows for k in r['additional_stable_by_ancestor']})
    report = dict(unique_events=len({key[:2] for key in ids}), pairs=len(rows),
                  groups=[dict(lepton=l, photon=g, pairs=n) for (l,g),n in combinations.most_common()],
                  additional_stable_median_per_pair={k:float(np.median([r['additional_stable_by_ancestor'][k] for r in rows])) for k in activity},
                  note='Truth after the observable gate. Exact record signatures, not exclusive rate measurements; charges are pooled in the summary.',
                  rows=rows)
    a.out.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
