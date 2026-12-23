#!/usr/bin/env python3
"""Replay BDT-selected photons and audit the separate reconstruction of their truth siblings."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np
import uproot

from central_loose import MC, RP, PHOTON_MIN_ENERGY, is_c_hadron
from central_missing_truth import nearest_b
from central_truth_composition import mode, FIELDS, PDG, BEGIN, END, LINK, RECO, SIM
from central_loose_report import count

MOM = ('momentum.x', 'momentum.y', 'momentum.z')
MASS = MC+'mass'
TYPE, ENERGY = RP+'type', RP+'energy'
BRANCHES = FIELDS + [MC+x for x in MOM] + [MASS, TYPE, ENERGY] + [RP+x for x in MOM]
NEUTRALS = {111, 221, 223, 331, 113, 311, 310, 130}


def audit(row, a):
    p = a[PDG]
    parents = [a[LINK][i:j] for i,j in zip(a[BEGIN], a[END])]
    children = defaultdict(list)
    for i, ps in enumerate(parents):
        for j in ps:
            children[j].append(i)
    forward, inverse = {}, defaultdict(set)
    for r,m in zip(a[RECO], a[SIM]):
        forward.setdefault(r,m)
        inverse[m].add(r)
    lepton, photon = (count(row[k+'_rp_index']) for k in ('lepton','photon'))
    ml, mg = forward.get(lepton), forward.get(photon)
    for truth, key in [(ml,'lepton'), (mg,'photon')]:
        expected = row['mc_'+key+'_pdg']
        if (p[truth] if truth is not None else None) != (int(float(expected)) if expected else None):
            raise ValueError('stored selected association does not reproduce')
    if not np.isclose(a[ENERGY][photon], float(row['photon_e']), rtol=0, atol=1e-5):
        raise ValueError('stored selected photon energy does not reproduce')
    lp = parents[ml][0] if ml is not None and parents[ml] else None
    b = nearest_b(ml, parents, p) if ml is not None else None
    if b != (count(row['mc_lepton_b_ancestor_index']) if row['mc_lepton_b_ancestor_index'] else None):
        raise ValueError('stored lepton B ancestor does not reproduce')
    bd = [p[i] for i in children[b]] if b is not None else []
    decay = (mode(bd, abs(p[ml])) if b is not None and lp == b else
             'cascade charm' if lp is not None and is_c_hadron(p[lp]) else 'other')
    gp = parents[mg][0] if mg is not None and parents[mg] else None
    parent = p[gp] if gp is not None else None
    parent_kids = children[gp] if gp is not None else []
    siblings = []
    if mg is not None and p[mg] == 22 and abs(parent or 0) in NEUTRALS:
        truth_vec = np.array([a[MC+k] for k in MOM]).T
        reco_vec = np.array([a[RP+k] for k in MOM]).T
        for sib in parent_kids:
            if sib == mg or p[sib] != 22:
                continue
            q = truth_vec[sib]; energy = float(np.sqrt(q@q + a[MASS][sib]**2))
            q0 = truth_vec[mg]; cosine = (q@q0)/(np.linalg.norm(q)*np.linalg.norm(q0))
            matches = []
            for match in sorted(inverse[sib]):
                e = a[ENERGY][match]
                vec = reco_vec[photon] + reco_vec[match]
                mass2 = (a[ENERGY][photon]+e)**2 - vec@vec
                matches.append(dict(reco_type=a[TYPE][match], reco_energy_gev=e, shares_selected_photon=match==photon,
                                    eligible_separate_photon=match!=photon and a[TYPE][match]==22 and e>=PHOTON_MIN_ENERGY,
                                    pair_mass_gev=float(np.sqrt(max(0., mass2))) if match!=photon else None))
            siblings.append(dict(truth_energy_gev=energy, truth_below_candidate_threshold=energy<PHOTON_MIN_ENERGY,
                                 angle_rad=float(np.arccos(np.clip(cosine,-1.,1.))), reco_matches=matches))
    return dict(source=row['source'], event_entry=count(row['event_entry']), bdt_score=row['bdt_score'],
                loose_pi0_veto_passed=bool(float(row['pass_pi0veto'])), pair_class=row['mc_pair_class'],
                b_decay_group=decay, lepton_B_pdg=p[b] if b is not None else None, B_daughters=bd,
                lepton_parent_pdg=p[lp] if lp is not None else None, photon_parent_pdg=parent,
                photon_parent_daughters=[p[i] for i in parent_kids], photon_siblings=siblings)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('roster', type=Path)
    p.add_argument('--out', required=True, type=Path)
    a = p.parse_args()
    rows = json.loads(a.roster.read_text())
    if not rows or len({(r['source'],r['event_entry']) for r in rows})!=len(rows):
        p.error('expected distinct selected events')
    results = []
    for row in rows:
        entry = count(row['event_entry'])
        with uproot.open(row['source']) as f:
            data=f['events'].arrays(BRANCHES, entry_start=entry, entry_stop=entry+1,how=dict)
            results.append(audit(row,{k:v[0].to_list() for k,v in data.items()}))
    groups = Counter(r['b_decay_group'] for r in results)
    a.out.write_text(json.dumps(dict(events=len(results),lepton_modes=groups,rows=results,
                                     note='Truth-only; association to one reco photon is not itself proof of a shower merge.'),
                                indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
