#!/usr/bin/env python3
"""Score a common-event Delphes pair and export roster and observable candidate tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot
import xgboost as xgb

from gg_regenerated_closure import GEN
from gg_pi0_veto import partners, read_event
from survivor_ancestry import Event

REPO = Path(__file__).resolve().parents[2]
WINDOWS = json.loads((REPO / 'docs/data/gg_pi0_veto_designs_angular_20261206.json').read_text())[
    'configs']['idea_delphes|tower (closure)']['windows_gev']
GEN_FIELDS = GEN + tuple(f'Particle/Particle.vertex.{a}' for a in 'xyz')


def same_generated_events(trees, expected):
    if any(t.num_entries != expected for t in trees):
        raise ValueError(f'expected {expected} EDM events per arm, found {[t.num_entries for t in trees]}')
    stamps = []
    for begin in range(0, expected, 256):
        arrays = [t.arrays(GEN_FIELDS, entry_start=begin, entry_stop=min(begin + 256, expected), how=tuple) for t in trees]
        for pair in zip(zip(*arrays[0]), zip(*arrays[1])):
            a, b = [[np.asarray(v).tobytes() for v in row] for row in pair]
            if a != b:
                raise ValueError(f'generator records differ at entry {len(stamps)}')
            h = hashlib.sha256()
            for v in a:
                h.update(len(v).to_bytes(4, 'little')); h.update(v)
            stamps.append(h.hexdigest())
    if len(set(stamps)) != expected:
        raise ValueError('duplicate generator records')
    return stamps


def component(ev, i, j):
    links = [set(ev.mc_of.get(k, ())) for k in (i, j)]
    for pdg, label in [(111, 'merged_pi0'), (221, 'merged_eta')]:
        for reco in links:
            parents = [p for g in reco if ev.d['pdg'][g] == 22 for p in ev.parents(g) if ev.d['pdg'][p] == pdg]
            if len(parents) != len(set(parents)):
                return label
    if all(len(a) == 1 for a in links):
        g1, g2 = (next(iter(a)) for a in links)
        if g1 != g2 and all(ev.d['pdg'][g] == 22 for g in (g1, g2)):
            for p in set(ev.parents(g1)) & set(ev.parents(g2)):
                species = abs(ev.d['pdg'][p])
                if species in (511, 531) and set(ev.kids(p)) == {g1, g2}:
                    return 'genuine_B0_gg' if species == 511 else 'genuine_Bs_gg'
    return 'continuum'


def _neutral_kstar_pair(ev, i, j):
    """Truth-only diagnostic; match an associated gamma and photon(s) from the bachelor pi0."""
    pdg = ev.d['pdg']
    links = [set(ev.mc_of.get(k, ())) for k in (i, j)]
    for rad, pion in (links, links[::-1]):
        for g in rad:
            if pdg[g] != 22:
                continue
            for b in ev.parents(g):
                if abs(pdg[b]) != 511:
                    continue
                children = ev.kids(b)
                if len(children) != 2:
                    continue
                kst = next((k for k in children if abs(pdg[k]) == 313), None)
                if kst is None:
                    continue
                daughters = ev.kids(kst)
                if sorted(abs(pdg[k]) for k in daughters) not in ([111, 310], [111, 311], [111, 130]):
                    continue
                pi0 = next(k for k in daughters if pdg[k] == 111)
                pi0_photons = {k for k in ev.kids(pi0) if pdg[k] == 22}
                matched = pion & pi0_photons
                if matched:
                    if rad != {g} or pion != matched:
                        return 'kst_rad_plus_pi0_mixed'
                    return 'kst_rad_plus_merged_pi0' if len(matched) > 1 else 'kst_rad_plus_one_pi0_photon'
    return 'kst_other_combination'


def score(stable, stage1_path, roster, features, booster, out, *, label=component):
    cols = ['input_entry', 'gg_mass', 'gg_photon1_index', 'gg_photon2_index'] + features
    with uproot.open(stage1_path) as f:
        if int(f['eventsProcessed'].member('fVal')) != len(roster):
            raise ValueError(f'{stage1_path}: eventsProcessed disagrees with the roster')
        a = f['events'].arrays(cols)
    m = ak.to_numpy(ak.flatten(a.gg_mass))
    if len(m):
        x = np.column_stack([ak.to_numpy(ak.flatten(a[c])).astype(np.float32) for c in features])
        x[~np.isfinite(x)] = -999.0
        scores = booster.predict(xgb.DMatrix(x, nthread=1))
    else:
        scores = np.empty(0)
    used = set(); offset = 0
    with out.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('event_id', 'candidate_slot', 'mass_gev', 'score', 'veto_pass', 'component'))
        for r in a:
            k = int(r.input_entry)
            if not 0 <= k < len(roster) or k in used:
                raise ValueError(f'{stage1_path}: invalid or repeated input_entry {k}')
            used.add(k)
            ev = read_event(stable, k)
            mc = Event(stable, k)
            for slot, (i, j) in enumerate(zip(r.gg_photon1_index, r.gg_photon2_index)):
                pair_partners = partners(ev, int(i), int(j))
                veto = any(e > t and WINDOWS[tag][0] < mass < WINDOWS[tag][1]
                           for es, masses in pair_partners for e, mass in zip(es, masses)
                           for tag, t in (('pi0', 0.2), ('eta', 1.0)))
                writer.writerow((roster[k], slot, float(m[offset]), float(scores[offset]), int(not veto), label(mc, i, j)))
                offset += 1
    if offset != len(m):
        raise ValueError(f'{stage1_path}: candidate columns disagree')
    return offset


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', nargs=2, required=True, metavar=('EDM', 'STAGE1'))
    parser.add_argument('--alternative', nargs=2, required=True, metavar=('EDM', 'STAGE1'))
    parser.add_argument('--events', type=int, required=True)
    parser.add_argument('--model', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--radiative-kst', action='store_true', help='label physical K*0 gamma candidate ancestry')
    args = parser.parse_args()
    if args.events < 1:
        parser.error('--events must be positive')
    model = args.model / 'model.json'
    features = json.loads((args.model / 'training_summary.json').read_text())['features']
    booster = xgb.Booster(params={'nthread': 1}); booster.load_model(str(model))
    args.out.mkdir(parents=True, exist_ok=True)
    with uproot.open(args.reference[0]) as fa, uproot.open(args.alternative[0]) as fb:
        ta, tb = fa['events'], fb['events']
        events = same_generated_events((ta, tb), args.events)
        with (args.out / 'roster.csv').open('w', newline='') as handle:
            handle.write('event_id\n'); handle.writelines(e + '\n' for e in events)
        label = _neutral_kstar_pair if args.radiative_kst else component
        counts = {name: score(tree, pair[1], events, features, booster, args.out / f'{name}.csv', label=label)
                  for name, tree, pair in [('reference', ta, args.reference), ('alternative', tb, args.alternative)]}
    info = dict(events=len(events), candidates=counts, veto_windows_gev=WINDOWS, model_sha256=hashlib.sha256(model.read_bytes()).hexdigest())
    (args.out / 'scoring.json').write_text(json.dumps(info, indent=2) + '\n')
    print(json.dumps(info))


if __name__ == '__main__':
    main()
