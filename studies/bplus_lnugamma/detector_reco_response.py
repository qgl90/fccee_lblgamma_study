#!/usr/bin/env python3
"""Reconstructed-signal detector-response closure for B+ -> l+ nu gamma.

The same reconstructed charged-channel candidates are rescored after applying
the named ECAL energy and direction response.  The BDT inputs affected by the
photon (energy, lepton separation, visible and corrected mass, hybrid roots,
rest-frame photon energies, hemisphere and event missing energy) are recomputed;
the neutral-partner veto and the photon reconstruction efficiency are held at
their nominal values.  This is a response closure on real reconstructed
candidates, not a new Delphes sample and not a detector ranking.

The resulting selection efficiencies are conditional on the frozen nominal
candidate construction.  They answer whether the charged BDT and the 500 MeV
selection are stable when the ECAL response changes, and they identify the
features that need a per-design full reconstruction.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from xgboost import XGBClassifier

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'calo_designs'))
from charged_bdt_pilot import FEATURES, get_table  # noqa: E402
from central_loose import INVARIANT_MASS_POLICY  # noqa: E402
from central_loose_report import count, inputs  # noqa: E402
from kinematics import B_MASS, corrected_mass, massless_solutions, rest_energy  # noqa: E402
import gg_detector_response as response  # noqa: E402

SQRT_S = 91.188
DESIGNS = ('idea_delphes', 'idea_crystal', 'cld', 'allegro', 'grainita', 'best')
LABELS = {'idea_delphes': 'IDEA towers', 'idea_crystal': 'IDEA crystal',
          'cld': 'CLD Si-W', 'allegro': 'ALLEGRO', 'grainita': 'GRAiNITA',
          'best': 'idealised best'}
ZERO = {'stochastic': 0.0, 'constant': 0.0, 'electronics': 0.0,
        'angular': -1.0, 'merge_mode': 'none'}


def digest(path):
    path = Path(path)
    if not path.is_dir():
        with path.open('rb') as stream:
            return hashlib.file_digest(stream, 'sha256').hexdigest()
    h = hashlib.sha256()
    for name in ('manifest.json', 'events.csv', 'candidates.csv'):
        with (path / name).open('rb') as stream:
            h.update(name.encode())
            h.update(hashlib.file_digest(stream, 'sha256').digest())
    return h.hexdigest()


def p4(e, pt, eta, phi):
    return np.array([float(e), float(pt) * math.cos(float(phi)),
                     float(pt) * math.sin(float(phi)), float(pt) * math.sinh(float(eta))])


def delta_r(eta1, phi1, eta2, phi2):
    dphi = math.atan2(math.sin(phi1 - phi2), math.cos(phi1 - phi2))
    return math.hypot(eta1 - eta2, dphi)


def unit(v):
    return np.asarray(v, float) / np.linalg.norm(v)


def smear(photon, design, draw):
    """Apply one paired ECAL draw to a massless reconstructed photon."""
    energy = float(photon[0])
    momentum = np.asarray(photon[1:], float)
    rel = float(response.energy_resolution(energy, *response.energy_terms(design)))
    sigma = float(response.direction_sigma(design, energy, response.sin_theta(momentum)))
    if not np.isfinite(rel) or not np.isfinite(sigma):
        raise ValueError('non-finite response parameter')
    direction = unit(momentum)
    helper = np.array([1.0, 0.0, 0.0])
    if abs(direction[0]) >= 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    tangent1 = unit(np.cross(direction, helper))
    tangent2 = np.cross(direction, tangent1)
    new_direction = unit(direction + sigma * (draw[0] * tangent1 + draw[1] * tangent2))
    new_energy = energy * (1.0 + rel * draw[2])
    return np.r_[new_energy, new_energy * new_direction]


def candidate_photon(row):
    return p4(row['photon_e'], row['photon_pt'], row['photon_eta'], row['photon_phi'])


def lepton_photon(row):
    return (p4(row['lepton_e'], row['lepton_pt'], row['lepton_eta'], row['lepton_phi']),
            candidate_photon(row))


def event_axis(row, ev):
    axis = unit([ev['thrust_x'], ev['thrust_y'], ev['thrust_z']])
    return axis if int(float(row['lepton_hemi'])) == 1 else -axis


def recompute(row, ev, photon):
    """Recompute the photon-dependent BDT inputs from a response-shifted photon."""
    lepton = p4(row['lepton_e'], row['lepton_pt'], row['lepton_eta'], row['lepton_phi'])
    old_photon = candidate_photon(row)
    axis = event_axis(row, ev)
    visible = lepton + photon
    m2 = visible[0] ** 2 - float(visible[1:] @ visible[1:])
    m_vis = math.sqrt(m2) if m2 > 0.0 else 0.0
    m_corr = corrected_mass(visible, tuple(axis))
    try:
        solutions = massless_solutions(visible, tuple(axis), B_MASS)
    except ValueError:
        solutions = ()
    eg = [rest_energy(photon, sol) for sol in solutions]
    eg_min = min(eg) if eg else float('nan')
    eg_max = max(eg) if eg else float('nan')
    pass_eg = bool(len(solutions) > 1 and min(eg) > 1.0)
    eta_new = math.asinh(photon[3] / max(math.hypot(photon[1], photon[2]), 1e-12))
    phi_new = math.atan2(photon[2], photon[1])
    dr = delta_r(float(row['lepton_eta']), float(row['lepton_phi']), eta_new, phi_new)
    delta_e = float(photon[0] - old_photon[0])
    delta_p = np.asarray(photon[1:] - old_photon[1:], float)
    p_miss = np.array([float(ev['px_miss']), float(ev['py_miss']), float(ev['pz_miss'])])
    e_miss_new = float(ev['e_miss']) - delta_e
    p_miss_new = p_miss - delta_p
    m_miss2 = e_miss_new * e_miss_new - float(p_miss_new @ p_miss_new)
    pass_mvis = bool(0.5 < m_vis < 5.0)
    pass_mcorr = bool(m_corr > 3.0)
    pass_all = bool(float(row['pass_same_hemi']) and float(row['pass_b_proxy']) and pass_eg
                    and pass_mvis and pass_mcorr and float(row['pass_pi0veto']) and float(row['pass_iso']))
    values = {key: float(row[key]) if row.get(key) not in (None, '') else np.nan
              for key in FEATURES}
    values.update(photon_e=float(photon[0]), photon_dr_lepton=float(dr), m_vis=float(m_vis),
                  m_corr=float(m_corr), hybrid_n_roots=float(len(solutions)),
                  e_gamma_star_min=float(eg_min), e_gamma_star_max=float(eg_max),
                  e_miss_hemi=float(row['e_miss_hemi']) - delta_e,
                  m_miss2_event=float(m_miss2))
    return dict(pass_all=pass_all, pass_eg=pass_eg, m_vis=m_vis, m_corr=m_corr,
                eg_min=eg_min, eg_max=eg_max, values=values)


def load_truth(path):
    with Path(path).open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    out = {}
    for row in rows:
        key = (Path(row['input_file']).name, count(row['event_entry']))
        if key in out:
            raise ValueError(f'duplicate truth entry {key}')
        out[key] = float(row['egamma_star'])
    return out


def load_signal(paths, truth):
    out = {}
    for flavour, path in paths:
        path = Path(path)
        source, n, rows = get_table(path, policy=INVARIANT_MASS_POLICY)
        with inputs(path) as get:
            events = {count(r['event_entry']): r for r in csv.DictReader(get('events.csv').splitlines())}
        if len(events) != n:
            raise ValueError(f'{path}: events.csv does not cover every processed event')
        name = Path(source).name
        allowed = {entry for entry in events if truth.get((name, entry), 0.0) > 1.0}
        out.setdefault(flavour, {})
        for entry in allowed:
            out[flavour].setdefault(entry, [])
        for row in rows:
            if not all(float(row[k]) for k in ('pass_same_hemi', 'pass_b_proxy')):
                continue
            entry = count(row['event_entry'])
            if entry not in events:
                raise ValueError(f'{path}: candidate event missing from events.csv')
            if entry in allowed:
                out[flavour].setdefault(entry, []).append(row)
    return out


def score(model, rows):
    if not rows:
        return np.empty(0)
    x = np.asarray([[r['values'][k] if np.isfinite(r['values'][k]) else np.nan for k in FEATURES]
                    for r in rows], np.float32)
    return model.predict_proba(x)[:, 1]


def aggregate(data, events, design, model, threshold, toys, seed):
    base_eff, bdt_eff, tight_eff = [], [], []
    mcorr, egstar = [], []
    per_flavour = {f: dict(events=len(data[f]), baseline=[], bdt=[], tight=[]) for f in ('e', 'mu')}
    for toy in range(toys):
        rng = np.random.default_rng(seed + 1000 * toy)
        base = {f: 0 for f in ('e', 'mu')}
        bdt = {f: 0 for f in ('e', 'mu')}
        tight = {f: 0 for f in ('e', 'mu')}
        for flavour in ('e', 'mu'):
            for entry, rows in data[flavour].items():
                ev = events[flavour][entry]
                draws = rng.normal(size=(len(rows), 4))
                values = []
                for row, draw in zip(rows, draws):
                    shifted = smear(candidate_photon(row), design, draw)
                    values.append(recompute(row, ev, shifted))
                if any(v['pass_all'] for v in values):
                    base[flavour] += 1
                scores = score(model, values)
                if len(scores):
                    best = int(np.argmax(scores))
                    top = rows[best]
                    if float(top['pass_neutral_veto_500']) and scores[best] >= threshold:
                        bdt[flavour] += 1
                        mcorr.append(values[best]['m_corr'])
                        if 4.8 <= values[best]['m_corr'] <= 5.6:
                            tight[flavour] += 1
                        if np.isfinite(values[best]['eg_min']):
                            egstar.append(values[best]['eg_min'])
        for flavour in ('e', 'mu'):
            per_flavour[flavour]['baseline'].append(base[flavour] / len(data[flavour]))
            per_flavour[flavour]['bdt'].append(bdt[flavour] / len(data[flavour]))
            per_flavour[flavour]['tight'].append(tight[flavour] / len(data[flavour]))
        base_eff.append((base['e'] + base['mu']) / (len(data['e']) + len(data['mu'])))
        bdt_eff.append((bdt['e'] + bdt['mu']) / (len(data['e']) + len(data['mu'])))
        tight_eff.append((tight['e'] + tight['mu']) / (len(data['e']) + len(data['mu'])))
    return dict(
        generated_events=len(data['e']) + len(data['mu']),
        fiducial_definition='generator-level E_gamma* > 1 GeV from the truth kinematics table',
        toys=toys,
        baseline_efficiency=float(np.mean(base_eff)),
        baseline_efficiency_std=float(np.std(base_eff)),
        bdt_efficiency=float(np.mean(bdt_eff)),
        bdt_efficiency_std=float(np.std(bdt_eff)),
        tight_bdt_efficiency=float(np.mean(tight_eff)),
        tight_bdt_efficiency_std=float(np.std(tight_eff)),
        selected_mcorr_gev=_stats(mcorr),
        selected_egstar_gev=_stats(egstar),
        per_flavour={f: dict(events=len(data[f]),
                             baseline_mean=float(np.mean(per_flavour[f]['baseline'])),
                             baseline_std=float(np.std(per_flavour[f]['baseline'])),
                             bdt_mean=float(np.mean(per_flavour[f]['bdt'])),
                             bdt_std=float(np.std(per_flavour[f]['bdt'])),
                             tight_mean=float(np.mean(per_flavour[f]['tight'])),
                             tight_std=float(np.std(per_flavour[f]['tight'])))
                      for f in ('e', 'mu')},
    )


def _stats(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    if not len(values):
        return dict(median=None, half68=None, n=0)
    q = np.quantile(values, [0.16, 0.5, 0.84])
    return dict(median=float(q[1]), half68=float((q[2] - q[0]) / 2.0), n=int(len(values)))


def figure(report, path):
    names = [n for n in report['designs'] if n in DESIGNS]
    labels = [LABELS[n] for n in names]
    y = np.arange(len(names))
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.6))
    base = [100 * report['designs'][n]['baseline_efficiency'] for n in names]
    bdt = [100 * report['designs'][n]['bdt_efficiency'] for n in names]
    width = 0.38
    axes[0].barh(y - width / 2, base, height=width, label='loose baseline', color='#9ecae1')
    axes[0].barh(y + width / 2, bdt, height=width, label='BDT selected', color='#08519c')
    axes[0].set_yticks(y); axes[0].set_yticklabels(labels); axes[0].invert_yaxis()
    axes[0].set_xlabel('signal events [%]'); axes[0].set_title('Reconstructed acceptance', loc='left')
    axes[0].set_xlim(0, max(max(base), max(bdt)) * 1.25)
    axes[0].legend(frameon=False, loc='lower right')
    mw = [report['designs'][n]['selected_mcorr_gev']['half68'] or 0 for n in names]
    axes[1].barh(y, mw, color='#4c78a8', height=0.62)
    axes[1].set_yticks(y); axes[1].set_yticklabels(labels); axes[1].invert_yaxis()
    axes[1].set_xlabel(r'$m_{\rm corr}$ half-68 [GeV]'); axes[1].set_title('Selected corrected mass', loc='left')
    axes[1].set_xlim(0, max(mw) * 1.25 if max(mw) > 0 else 1)
    ew = [report['designs'][n]['selected_egstar_gev']['half68'] or 0 for n in names]
    axes[2].barh(y, ew, color='#f58518', height=0.62)
    axes[2].set_yticks(y); axes[2].set_yticklabels(labels); axes[2].invert_yaxis()
    axes[2].set_xlabel(r'$E_\gamma^*$ half-68 [GeV]'); axes[2].set_title('Selected photon energy', loc='left')
    axes[2].set_xlim(0, max(ew) * 1.25 if max(ew) > 0 else 1)
    for ax in axes:
        ax.grid(axis='x', alpha=.25)
        ax.set_axisbelow(True)
    fig.suptitle('Reconstructed-signal detector-response closure (same candidates, named ECAL response)', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--signal', action='append', nargs=2, metavar=('FLAVOUR', 'PATH'), required=True)
    p.add_argument('--truth', type=Path,
                   default=REPO / 'outputs/studies/bplus_lnugamma_phsp_veto500_validation/truth/kinematics_table.csv')
    p.add_argument('--model-dir', type=Path,
                   default=REPO / 'outputs/studies/bplus_lnugamma/corrected_mass500_v4/model')
    p.add_argument('--designs', type=Path, default=REPO / 'config/calo_designs_v3.json')
    p.add_argument('--toys', type=int, default=20)
    p.add_argument('--seed', type=int, default=20261213)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--figure', type=Path, required=True)
    a = p.parse_args()
    paths = []
    for item in a.signal:
        if len(item) != 2:
            p.error('--signal expects FLAVOUR PATH')
        paths.append(tuple(item))
    meta = json.loads((a.model_dir / 'report.json').read_text())
    threshold = float(meta['threshold'])
    if tuple(meta['features']) != FEATURES:
        raise ValueError('model feature order changed')
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir / 'classifier.json')
    table = {d['name']: d for d in json.loads(a.designs.read_text())['designs']}
    truth = load_truth(a.truth)
    data = load_signal(paths, truth)
    events = {}
    for flavour, path in paths:
        with inputs(Path(path)) as get:
            events[flavour] = {count(r['event_entry']): r for r in csv.DictReader(get('events.csv').splitlines())}
    report = {
        'note': ('Reconstructed-signal response closure. The same nominal B+ candidates are used in '
                 'every design; only the photon energy and direction response changes. Photon-dependent '
                 'BDT inputs are recomputed and the frozen BDT and 500 MeV selection are reapplied. '
                 'Neutral-partner veto, photon efficiency, shower merging and full per-design '
                 'reconstruction are not modelled. Not a detector ranking.'),
        'threshold': threshold,
        'seed': a.seed,
        'toys': a.toys,
        'truth_file': str(a.truth),
        'inputs': {str(path): digest(path) for _, path in paths},
        'designs': {},
    }
    for name in DESIGNS:
        design = table[name]
        report['designs'][name] = {
            'parameters': {k: design.get(k) for k in ('stochastic', 'constant', 'electronics',
                                                       'angular', 'angular_a', 'note')},
            **aggregate(data, events, design, model, threshold, a.toys, a.seed),
        }
    # Identity closure: recomputation must recover the nominal selection.
    report['identity_zero_response'] = aggregate(data, events, ZERO, model, threshold, 1, a.seed)
    a.out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    figure(report, a.figure)
    print(json.dumps({name: {'baseline': report['designs'][name]['baseline_efficiency'],
                             'bdt': report['designs'][name]['bdt_efficiency'],
                             'mcorr_half68': report['designs'][name]['selected_mcorr_gev']['half68'],
                             'egstar_half68': report['designs'][name]['selected_egstar_gev']['half68']}
                      for name in DESIGNS}, indent=2))


if __name__ == '__main__':
    main()
