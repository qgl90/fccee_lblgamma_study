#!/usr/bin/env python3
"""Compare rho/K* mass assignments on truth-matched IDEA objects, not selected yields."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import uproot

from kstar_bd_rate_audit import ASSOC
from kstar_programme_baseline import REFERENCE, REPO
from radiative_central_truth_audit import FIELDS

RHO_WINDOW = (.630, .920)
B_WINDOW = (5.150, 5.490)
KSTAR_WINDOW = (.79555, .99555)
MPI, MK = .13957039, .493677
MOM = [f'ReconstructedParticles/ReconstructedParticles.momentum.{axis}' for axis in 'xyz']
ENERGY = 'ReconstructedParticles/ReconstructedParticles.energy'
CHARGE = 'ReconstructedParticles/ReconstructedParticles.charge'
PHOTONS = 'Photon#0/Photon#0.index'
KEYS = [FIELDS[0], *FIELDS[4:], *ASSOC, *MOM, ENERGY, CHARGE, PHOTONS]


def within(x, window):
    return window[0] < x < window[1]


def chains(pdg, begin, end, daughter, resonance):
    for b in np.flatnonzero(abs(pdg) == 511):
        direct = daughter[begin[b]:end[b]]
        r = direct[pdg[direct] == (113 if resonance == 113 else 313*np.sign(pdg[b]))]
        photon = direct[pdg[direct] == 22]
        if len(direct) != 2 or len(r) != 1 or len(photon) != 1:
            continue
        children = daughter[begin[r[0]]:end[r[0]]]
        tracks = children[pdg[children] != 22]  # Allow additional resonance-daughter FSR photons.
        sign = int(np.sign(pdg[b]))
        expected = [-211, 211] if resonance == 113 else sorted((321*sign, -211*sign))
        if sorted(pdg[tracks]) == expected:
            yield int(pdg[b]), [*tracks, photon[0]]


def masses(momentum, photon_energy):
    p2 = np.einsum('ij,ij->i', momentum[:2], momentum[:2])
    epi = np.sqrt(p2 + MPI**2)
    ek = np.sqrt(p2 + MK**2)
    pair_e = epi.sum()
    pair_p2 = np.dot(momentum[:2].sum(axis=0), momentum[:2].sum(axis=0))
    full_p2 = np.dot(momentum.sum(axis=0), momentum.sum(axis=0))
    return (float(np.sqrt(max(pair_e**2-pair_p2, 0.))),
            float(np.sqrt(max((pair_e+photon_energy)**2-full_p2, 0.))),
            np.sqrt(np.maximum((pair_e+ek-epi)**2-pair_p2, 0.)))


def inspect(path, resonance, events):
    with uproot.open(path) as root:
        tree = root['events']
        if tree.num_entries < events:
            raise ValueError(f'{path}: fewer than {events} events')
        a = tree.arrays(KEYS, entry_stop=events, library='np', how=dict)
        file_uuid = str(root.file.uuid)
        entries = tree.num_entries
    log = path.parent.parent/'logs'/(path.name.removesuffix('_IDEA_edm4hep.root')+'.production.log')
    with log.open() as f:
        settings = next(f).strip()
        hashes = dict(line.removeprefix('input=').strip().split(' sha256=') for line in (next(f) for _ in range(4)))
    counts = Counter({key: 0 for key in ('direct_plus_511', 'direct_minus_511', 'unique_chain_events',
                                         'matched_objects', 'rho_mass', 'rho_and_B_mass',
                                         'rho_and_B_mass_after_alternate_kstar_veto')})
    for pdg, db, de, d, ar, am, px, py, pz, e, q, photons in zip(*(a[k] for k in KEYS), strict=True):
        direct = list(chains(pdg, db, de, d, resonance))
        for sign, _ in direct:
            counts['direct_plus_511' if sign > 0 else 'direct_minus_511'] += 1
        if len(direct) != 1:
            continue
        counts['unique_chain_events'] += 1
        links = [ar[am == i] for i in direct[0][1]]
        if any(len(x) != 1 for x in links):
            continue
        r = np.array([x[0] for x in links])
        if (any(np.count_nonzero(ar == i) != 1 for i in r) or r[2] not in photons
                or q[r[0]]*q[r[1]] >= 0):
            continue
        counts['matched_objects'] += 1
        m_pipi, m_pipig, m_kpi = masses(np.stack((px[r], py[r], pz[r]), axis=1), float(e[r[2]]))
        if within(m_pipi, RHO_WINDOW):
            counts['rho_mass'] += 1
            if within(m_pipig, B_WINDOW):
                counts['rho_and_B_mass'] += 1
                if not any(within(m, KSTAR_WINDOW) for m in m_kpi):
                    counts['rho_and_B_mass_after_alternate_kstar_veto'] += 1
    return {'input': str(path), 'uuid': file_uuid, 'entries': entries, 'analyzed': events,
            'settings': settings, 'production_input_hashes': hashes, 'counts': dict(counts)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rho', required=True, type=Path)
    p.add_argument('--kstar', required=True, type=Path)
    p.add_argument('--events-per-file', type=int, default=500, choices=range(1, 501), metavar='1..500')
    p.add_argument('--out', required=True, type=Path)
    args = p.parse_args()
    rho = inspect(args.rho, 113, args.events_per_file)
    kstar = inspect(args.kstar, 313, args.events_per_file)
    if rho['uuid'] == kstar['uuid'] or any(
        v != kstar['production_input_hashes'].get(k) for k, v in rho['production_input_hashes'].items()
        if k.startswith('cards/')
    ):
        raise ValueError('need distinct inputs with the same recorded production cards')
    ref = json.loads((REPO/REFERENCE).read_text())
    bf, norm = ref['branching_fractions'], ref['published_fcc_benchmark']
    n_bd = 2*1e12*norm['z_hadronic_bf']*norm['r_b']*norm['f_d']
    n_rho = n_bd*bf['bd_rho0_gamma']['value']  # B(rho0 -> pi+pi-) taken as unity, as in LHCb.
    n_kstar = n_bd*bf['bd_kstar_gamma']['value']*bf['kstar0_charged_kpi']['value']
    result = {'scope': 'Truth-seeded three-object kinematic overlap at nominal IDEA. No vertices, PID, BDT or combinatorial candidates. Not a selected efficiency or physics reach.',
              'windows_gev': {'pipi': RHO_WINDOW, 'pipigamma': B_WINDOW, 'alternate_kpi_veto': KSTAR_WINDOW},
              'generated_visible_rate_benchmark_per_tera_z': {'rho': n_rho, 'kstar': n_kstar, 'kstar_over_rho': n_kstar/n_rho},
              'inputs': {'rho': rho, 'kstar': kstar}}
    args.out.write_text(json.dumps(result, indent=2)+'\n')
    for name, row in result['inputs'].items():
        print(name, row['counts'])


if __name__ == '__main__':
    main()
