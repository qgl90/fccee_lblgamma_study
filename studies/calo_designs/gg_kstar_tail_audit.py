#!/usr/bin/env python3
"""Audit the energies and directions of archived high-mass radiative candidates on replay."""
import argparse
import csv
import json
from pathlib import Path
import tarfile

import numpy as np
import uproot

from gg_zbb_paired_score import read_event, Event


def mass(p):
    p = np.asarray(p, dtype=np.float64)
    return float(np.sqrt(max(0., p[0]**2 - p[1:] @ p[1:])))


def direction_angle(a, b):
    cos = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.arccos(np.clip(cos, -1., 1.)))


def audit(replay, archive, entries):
    columns = ['input_entry', 'gg_photon1_index', 'gg_photon2_index']
    elems = []
    with tarfile.open(archive) as ar:
        def rows(member):
            return list(csv.DictReader(ar.extractfile(member).read().decode().splitlines()))

        full_ids = [r['event_id'] for r in rows('scored/roster.csv')]
        prefix = {full_ids[e]: e for e in entries}
        for arm, card in [('reference', 'idea020'), ('alternative', 'idea010')]:
            archived = {(r['event_id'], r['candidate_slot']): r for r in rows(f'scored/{arm}.csv') if r['event_id'] in prefix}
            with (replay/'scored'/f'{arm}.csv').open(newline='') as h:
                live = {(r['event_id'], r['candidate_slot']): r for r in csv.DictReader(h) if r['event_id'] in prefix}
            if live != archived:
                raise ValueError(f'{arm}: bounded replay does not match original selected event records')
            with uproot.open(replay/f'reco_{card}'/'stage1_v5.root') as reco, uproot.open(replay/f'{card}.root') as f:
                tree = f['events']
                stages = {int(r.input_entry): r for r in reco['events'].arrays(columns) if int(r.input_entry) in entries}
                for (key, slot), record in archived.items():
                    if record['component'] != 'kst_rad_plus_merged_pi0':
                        continue
                    entry = prefix[key]
                    stage = stages[entry]
                    ei = [int(stage[name][int(slot)]) for name in columns[1:]]
                    eflow = np.stack(read_event(tree, entry)[:4], axis=1)
                    ev = Event(tree, entry)
                    links = [sorted(set(ev.mc_of[i])) for i in ei]
                    rad, pion = sorted(links, key=len)
                    if len(rad) != 1 or len(pion) != 2:
                        raise ValueError(f'{arm} {entry}: expected a radiative photon plus a merged pi0')
                    b = next(p for p in ev.parents(rad[0]) if abs(ev.d['pdg'][p])==511)
                    kst = next(p for p in ev.kids(b) if abs(ev.d['pdg'][p])==313)
                    k = next(p for p in ev.kids(kst) if abs(ev.d['pdg'][p]) in (130,310,311))
                    if abs(ev.d['pdg'][k]) == 311:
                        k = next(p for p in ev.kids(k) if abs(ev.d['pdg'][p]) in (130,310))
                    truth = []
                    for associated in links:
                        ps = np.array([[ev.d[a][p] for a in ('px','py','pz')] for p in associated])
                        truth.append(np.r_[np.linalg.norm(ps, axis=1).sum(), ps.sum(axis=0)])
                    measured = eflow[ei]
                    g = links.index(rad)
                    ratio = measured[:,0]/[v[0] for v in truth]
                    m_reco = mass(measured.sum(axis=0))
                    if not np.isclose(m_reco, float(record['mass_gev']), rtol=1e-5):
                        raise ValueError(f'{arm} {entry}: candidate and EDM pair mass do not agree')
                    # Use the actual individual candidate p4s. The counterfactual
                    # keeps their measured momenta per unit energy and swaps only E.
                    rescaled = measured.astype(float) / ratio[:, None]
                    projected = measured.astype(float)
                    projected[:,1:] *= (projected[:,0]/np.linalg.norm(projected[:,1:], axis=1))[:,None]
                    elems.append(dict(arm=arm, event_entry=entry, event_id=key,
                                      proposed_kaon_pdg=ev.d['pdg'][k], kaon_daughters_pdg=[ev.d['pdg'][p] for p in ev.kids(k)],
                                      mc_mass_gev=mass(np.sum(truth,axis=0)), reco_mass_gev=m_reco,
                                      reco_mass_with_truth_energies_gev=mass(rescaled.sum(axis=0)),
                                      massless_photon_hypothesis_gev=mass(projected.sum(axis=0)),
                                      raw_radiative_object_mass_gev=mass(measured[g]),
                                      raw_pi0_object_mass_gev=mass(measured[1-g]),
                                      reco_opening_angle_rad=direction_angle(measured[0,1:],measured[1,1:]),
                                      true_opening_angle_rad=direction_angle(truth[0][1:],truth[1][1:]),
                                      radiative_energy_reco_over_truth=float(ratio[g]), pi0_energy_reco_over_truth=float(ratio[1-g]),
                                      radiative_direction_error_rad=direction_angle(measured[g,1:],truth[g][1:]),
                                      pi0_direction_error_rad=direction_angle(measured[1-g,1:],truth[1-g][1:]),
                                      score=float(record['score']), veto_pass=bool(int(record['veto_pass']))))
    if not elems:
        raise ValueError('no merged radiative candidates in the requested replay entries')
    return elems


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('replay', type=Path)
    p.add_argument('archive', type=Path)
    p.add_argument('entries', nargs='+', type=int)
    p.add_argument('--out', type=Path, required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(audit(a.replay,a.archive,set(a.entries)),indent=2)+'\n')


if __name__ == '__main__':
    main()
