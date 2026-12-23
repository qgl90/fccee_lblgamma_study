#!/usr/bin/env python3
"""Truth-matched signal diagnostic, not an efficiency of an observable selection.

Compare direction-free and hemisphere-based missing-momentum proxies with
mass-constrained fits using true direction (diagnostic) or signed reco thrust.
Truth is attached after reconstruction and used only to measure performance.
"""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np
import uproot

from central_loose import thrust_axis
from kinematics import corrected_mass, massless_solutions, rest_energy
from signal_kinematics import boost_to_rest

PF = 'ReconstructedParticles/ReconstructedParticles.'
MOM = ['momentum.' + axis for axis in 'xyz']
EGAMMA_EDGES = (1., 1.25, 1.5, 1.75, 2., 2.25, 2.65)


def mass2(p):
    return float(p[0]**2 - np.dot(p[1:], p[1:]))


def fit_observables(pl, pg, parent):
    if mass2(parent) <= 0.:
        return None
    q = np.asarray(parent) - pg
    q2 = mass2(q)
    cos_helicity = None
    if q[0] > 0. and q2 > 0.:
        lq = boost_to_rest(pl, q)[1:]
        gq = boost_to_rest(pg, q)[1:]
        norm = np.linalg.norm(lq)*np.linalg.norm(gq)
        if norm > 0.:
            cos_helicity = float(np.clip(-np.dot(lq, gq)/norm, -1., 1.))
    return dict(egamma=rest_energy(pg, parent), elepton=rest_energy(pl, parent),
                b_energy=float(parent[0]), b_momentum=float(np.linalg.norm(parent[1:])),
                lnu_mass2=q2, cos_helicity=cos_helicity)


def summarize_fit(rows, name):
    estimated = [(r, r[name]) for r in rows if r.get(name) is not None]
    residuals = {k: _dist([x[k]-r['truth_observables'][k] for r,x in estimated
                           if x[k] is not None and r['truth_observables'][k] is not None])
                 for k in ('egamma', 'elepton', 'b_energy', 'b_momentum', 'lnu_mass2', 'cos_helicity')}
    # Reconstruction underflow, in-range, overflow and missing are distinct.
    edges = np.asarray(EGAMMA_EDGES)
    matrix = np.zeros((len(edges)-1, len(edges)+2), dtype=int)
    for row in rows:
        ti = np.searchsorted(edges, row['truth_egamma'], side='right') - 1
        if ti < 0 or ti >= len(matrix):
            raise ValueError('fiducial event outside response truth axis')
        x = row.get(name)
        ri = len(edges)+1 if x is None else np.searchsorted(edges, x['egamma'], side='right')
        matrix[ti, ri] += 1
    return dict(n_reconstructed=len(estimated), residuals=residuals,
                egamma_pilot_response=dict(edges_gev=list(EGAMMA_EDGES), reco_columns=
                    ['underflow', *(f'bin_{i}' for i in range(len(edges)-1)), 'overflow', 'no_estimate'],
                    truth_to_reco_counts=matrix.tolist()))


def _dist(values):
    if not values:
        return None
    lo, med, hi = np.quantile(values, [.16, .50, .84])
    return dict(n=len(values), bias_median=float(med), half_central68=float((hi-lo)/2))


def run(source, kinematics, lepton, ecm):
    reco_lepton = {11: 'Electron', 13: 'Muon'}[lepton]
    species = {'l': reco_lepton, 'g': 'Photon'}
    group = {name: f'{col}#0/{col}#0.index' for name, col in species.items()}
    cols = ([PF + s for s in ('energy', *MOM)] +
            ['MCRecoAssociations#0/MCRecoAssociations#0.index',
             'MCRecoAssociations#1/MCRecoAssociations#1.index', *group.values()])
    with uproot.open(source) as f:
        data = f['events'].arrays(cols, how=dict)
    n = len(data[PF+'energy'])
    with kinematics.open(newline='') as handle:
        chains = [r for r in csv.DictReader(handle) if Path(r['input_file']).name == Path(source).name]
    if {int(r['event_entry']) for r in chains} != set(range(n)):
        raise ValueError(f'{kinematics} does not cover every generated entry in {source}')
    rows = []
    for chain in chains:
        eg = float(chain['egamma_star'])
        if eg <= 1.:
            continue
        entry = int(chain['event_entry'])
        d = {k: np.asarray(v[entry]) for k,v in data.items()}
        l, g = int(chain['lepton_index']), int(chain['photon_index'])
        direction = tuple(float(chain[f'b_p{a}']) for a in 'xyz')
        row = dict(event_entry=entry, candidate_slot=int(chain['chain_slot']), charge=1 if int(chain['b_pdg'])>0 else -1,
                   truth_egamma=eg, truth_elepton=float(chain['elepton_star']))
        truth_p4 = [np.asarray([float(chain[f'{particle}_{a}']) for a in ('E', 'px', 'py', 'pz')])
                    for particle in ('l', 'g', 'b')]
        row['truth_observables'] = fit_observables(*truth_p4)
        rows.append(row)
        linked = defaultdict(set)
        for ri, mi in zip(d['MCRecoAssociations#0/MCRecoAssociations#0.index'], d['MCRecoAssociations#1/MCRecoAssociations#1.index']):
            linked[int(mi)].add(int(ri))
        lm = linked[l].intersection(d[group['l']]); gm = linked[g].intersection(d[group['g']])
        row.update(lepton_matches=len(lm), photon_matches=len(gm))
        if len(lm) != 1 or len(gm) != 1 or lm == gm:
            continue
        pfo = np.column_stack([d[PF+s] for s in ('energy', *MOM)]).astype(float)
        pl, pg = pfo[next(iter(lm))], pfo[next(iter(gm))]
        visible = pl + pg
        row['visible_mass_gev'] = float(np.sqrt(max(0., visible[0]**2 - np.dot(visible[1:], visible[1:]))))
        missing = np.array([ecm, 0., 0., 0.]) - pfo.sum(axis=0)
        row['global_missing_mass_sq_gev2'] = float(missing[0]**2 - np.dot(missing[1:], missing[1:]))
        thrust, axis = thrust_axis(*pfo[:, 1:].T)
        axis *= 1. if np.dot(axis, visible[1:]) >= 0. else -1.
        row['thrust'] = thrust
        row['thrust_true_dir_angle_deg'] = float(np.degrees(np.arccos(
            np.clip(np.dot(axis, direction) / np.linalg.norm(direction), -1., 1.))))
        global_p = np.linalg.norm(missing[1:])
        if global_p > 0.:
            row['global_missing'] = fit_observables(pl, pg, visible + (global_p, *missing[1:]))
        hemi_deficit = ecm/2 - pfo[pfo[:, 1:] @ axis > 0., 0].sum()
        row['hemisphere_energy_deficit_gev'] = float(hemi_deficit)
        if global_p > 0. and hemi_deficit > 0. and np.dot(missing[1:], axis) > 0.:
            row['hemisphere_missing'] = fit_observables(
                pl, pg, visible + (hemi_deficit, *(hemi_deficit/global_p * missing[1:])))
        for tag, unit in [('true_dir', direction), ('thrust_dir', axis)]:
            row[f'{tag}_corrected_mass_gev'] = corrected_mass(visible, unit)
            roots = massless_solutions(visible, unit)
            row[f'{tag}_egamma_roots_gev'] = [rest_energy(pg, sol) for sol in roots]
            row[f'{tag}_elepton_roots_gev'] = [rest_energy(pl, sol) for sol in roots]
            if roots:
                # Independent of the neutrino truth: use the measured *global*
                # missing momentum to rank the two mass-constrained roots.
                chosen = min(range(len(roots)), key=lambda i: np.linalg.norm(np.asarray(roots[i][1:])-visible[1:]-missing[1:]))
                row[f'{tag}_global_ranked_root'] = chosen
                row[f'{tag}_global_constraint'] = fit_observables(pl, pg, roots[chosen])
                if tag == 'thrust_dir' and hemi_deficit > 0.:
                    ranked = min(roots, key=lambda sol: abs(sol[0]-visible[0]-hemi_deficit))
                    row['thrust_hemisphere_constraint'] = fit_observables(pl, pg, ranked)
    matched = [r for r in rows if 'visible_mass_gev' in r]

    def summarize(tag):
        root_key = f'{tag}_global_ranked_root'
        ranked = [r for r in matched if root_key in r]
        resolutions = {}
        for name, truth_key in [('egamma','truth_egamma'),('elepton','truth_elepton')]:
            errors = [r[f'{tag}_{name}_roots_gev'][r[root_key]] - r[truth_key] for r in ranked]
            resolutions[name] = _dist(errors)
        gkey = f'{tag}_egamma_roots_gev'
        return dict(n_roots=[sum(len(r[gkey]) == i for r in matched) for i in range(3)],
                    both_roots_above_1gev=sum(1 for r in ranked if min(r[gkey]) > 1.),
                    global_ranked_resolution_gev=resolutions)

    return dict(source=source, lepton_pdg=lepton, ecm_gev=ecm, generated_events=n, truth_fiducial=len(rows),
                matched_reco=len(matched), thrust_true_dir_angle_deg=_dist([r['thrust_true_dir_angle_deg'] for r in matched]),
                alternative_estimators={name:summarize_fit(rows, name) for name in
                    ('global_missing', 'hemisphere_missing', 'true_dir_global_constraint',
                     'thrust_dir_global_constraint', 'thrust_hemisphere_constraint')},
                true_dir=summarize('true_dir'), thrust_dir=summarize('thrust_dir'), events=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source')
    p.add_argument('--kinematics', type=Path, required=True)
    p.add_argument('--lepton', choices=(11,13), type=int, required=True)
    p.add_argument('--ecm', type=float, default=91.1876)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    report = run(args.source, args.kinematics, args.lepton, args.ecm)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(json.dumps({k:v for k,v in report.items() if k!='events'}))


if __name__ == '__main__':
    main()
