#!/usr/bin/env python3
"""Validate direct B semileptonic controls; never use forced counts as rates."""
import argparse
from collections import Counter
import json
from pathlib import Path

import uproot

# Parent magnitude, direct hadron of the positive-PDG B, and self-conjugation.
HADRONS = {
    'bplus2d0lnu': (521, -421, False), 'bplus2dst0lnu': (521, -423, False),
    'bplus2rho0lnu': (521, 113, True), 'bplus2omegalnu': (521, 223, True),
    'bplus2pi0lnu': (521, 111, True), 'bplus2etalnu': (521, 221, True),
    'bd2dstlnu': (511, -413, False), 'bd2d0starlnu': (511, -10411, False),
}
PDG = 'Particle/Particle.PDG'
BEGIN = 'Particle/Particle.daughters_begin'
END = 'Particle/Particle.daughters_end'
LINK = 'Particle#1/Particle#1.index'


def audit(path, species):
    parent, hadron, self_conjugate = HADRONS[species]
    with uproot.open(path) as source:
        mc = source['events'].arrays((PDG, BEGIN, END, LINK), library='ak', how=dict)
    signed_leptons = Counter()
    extra_photons = Counter()
    daughters = Counter()
    chains_per_event = Counter()
    for entry, (pdgs, first, last, links) in enumerate(zip(*(mc[k].to_list() for k in (PDG, BEGIN, END, LINK)))):
        matches = []
        for i, b in enumerate(pdgs):
            if abs(b) != parent:
                continue
            sign = 1 if b > 0 else -1
            expected_hadron = hadron if self_conjugate else sign * hadron
            indices = links[first[i]:last[i]]
            child_pdgs = [pdgs[j] for j in indices]
            direct = [p for p in child_pdgs if p != 22]
            for lepton in (11, 13):
                if sorted(direct) == sorted((expected_hadron, -sign * lepton, sign * (lepton+1))):
                    h = indices[child_pdgs.index(expected_hadron)]
                    matches.append((-sign*lepton, child_pdgs.count(22),
                                    tuple(sorted(abs(pdgs[j]) for j in links[first[h]:last[h]]))))
        if not matches:
            raise ValueError(f'{path} entry {entry}: missing {species} chain')
        # The inclusive opposite B may genuinely produce a second matching chain.
        chains_per_event[len(matches)] += 1
        for lepton, photons, secondary in matches:
            signed_leptons[lepton] += 1
            extra_photons[photons] += 1
            daughters[','.join(map(str, secondary)) or 'no daughters stored'] += 1
    if set(signed_leptons) != {-11, 11, -13, 13}:
        raise ValueError(f'{path}: missing charge or lepton flavour in pilot')
    return dict(path=str(path), events=len(mc[PDG]), matching_chains_per_event=dict(chains_per_event),
                direct_lepton_pdg=dict(signed_leptons), direct_photon_multiplicity=dict(extra_photons),
                direct_hadron_decay_pdg=dict(daughters))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage0', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    reports = {s: [audit(path, s) for path in sorted((a.stage0/s/'chunks').glob('*.root'))] for s in HADRONS}
    reports = {s: r for s, r in reports.items() if r}
    if not reports:
        p.error('no recognised control ROOT files under stage0')
    a.out.write_text(json.dumps(reports, indent=2) + '\n')


if __name__ == '__main__':
    main()
