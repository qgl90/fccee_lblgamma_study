#!/usr/bin/env python3
"""Paired parametric ECAL-resolution scan for B+ -> l+ nu gamma.

The same forced-PHSP truth four-vectors are reused for every calorimeter
scenario.  Only the photon energy and direction are smeared; the lepton, the
signed reconstructed thrust axis and the true B rest frame are held fixed.
This isolates the EM-calorimeter contribution to E_gamma* and to the
corrected mass.  It is not a detector simulation: shower merging, photon
efficiency, reconstruction and BDT retraining are not modelled.

Forced pi0/eta -> gamma gamma controls are used only to measure the fraction
of resolved truth pairs that remain inside the veto windows after the same
smearing.  A lost or merged partner is outside this test.
"""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import uproot
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'calo_designs'))
import gg_detector_response as response  # noqa: E402

DESIGNS = ('idea_delphes', 'idea_crystal', 'cld', 'allegro', 'grainita', 'best')
LABELS = {
    'idea_delphes': 'IDEA towers',
    'idea_crystal': 'IDEA crystal',
    'cld': 'CLD Si-W',
    'allegro': 'ALLEGRO',
    'grainita': 'GRAiNITA',
    'best': 'idealised best',
}
WINDOWS = {'pi0': (0.1013, 0.1866), 'eta': (0.5035, 0.5921)}
PDG = 'Particle/Particle.PDG'
BEGIN = 'Particle/Particle.daughters_begin'
END = 'Particle/Particle.daughters_end'
LINK = 'Particle#1/Particle#1.index'
MOM = tuple(f'Particle/Particle.momentum.{axis}' for axis in 'xyz')


def digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def four_vectors(p3, energy):
    p3 = np.asarray(p3, dtype=float)
    energy = np.asarray(energy, dtype=float)
    return np.concatenate([energy[:, None], p3], axis=1)


def observables(photon, lepton, b, axis):
    """Corrected mass and true-B-rest-frame photon energy, vectorized."""
    photon, lepton, b, axis = (np.asarray(x) for x in (photon, lepton, b, axis))
    visible = photon + lepton
    m2 = visible[..., 0] ** 2 - np.sum(visible[..., 1:] ** 2, axis=-1)
    longitudinal = np.sum(visible[..., 1:] * axis, axis=-1)
    pt = np.linalg.norm(visible[..., 1:] - longitudinal[..., None] * axis, axis=-1)
    mcorr = np.sqrt(np.maximum(0.0, m2) + pt * pt) + pt
    b2 = b[..., 0] ** 2 - np.sum(b[..., 1:] ** 2, axis=-1)
    egstar = (photon[..., 0] * b[..., 0]
              - np.sum(photon[..., 1:] * b[..., 1:], axis=-1)) / np.sqrt(b2)
    return mcorr, egstar


def smear(photon, design, rng, ntoys):
    """Return (ntoys, n, 4) photon four-vectors after energy/direction smearing."""
    energy = photon[:, 0]
    momentum = photon[:, 1:]
    rel = response.energy_resolution(energy, *response.energy_terms(design))
    sigma = response.direction_sigma(design, energy, response.sin_theta(momentum))
    if not np.all(np.isfinite(rel)) or not np.all(np.isfinite(sigma)):
        raise ValueError('non-finite response parameter for a signal photon')
    unit = response.unit_vectors(momentum)
    helper = np.tile(np.array([1.0, 0.0, 0.0]), (len(unit), 1))
    helper[np.abs(unit[:, 0]) >= 0.9] = (0.0, 1.0, 0.0)
    tangent1 = response.unit_vectors(np.cross(unit, helper))
    tangent2 = np.cross(unit, tangent1)
    draw = rng.normal(size=(ntoys, len(energy), 4))
    displacement = sigma[None, :, None] * (
        draw[:, :, 0, None] * tangent1[None] + draw[:, :, 1, None] * tangent2[None])
    direction = response.unit_vectors(unit[None] + displacement)
    smeared_energy = energy[None] * (1.0 + rel[None] * draw[:, :, 2])
    return np.concatenate(
        [smeared_energy[..., None], smeared_energy[..., None] * direction], axis=-1)


def load_signal(kinematics, event_paths):
    rows = []
    with Path(kinematics).open(newline='') as stream:
        for row in csv.DictReader(stream):
            if float(row['egamma_star']) > 1.0:
                rows.append(row)
    if not rows:
        raise ValueError('no fiducial signal rows')
    event_table = {}
    for path in event_paths:
        with Path(path).open(newline='') as stream:
            for row in csv.DictReader(stream):
                event_table[(Path(row['input_file']).name, int(float(row['event_entry'])))] = row
    keys = [(Path(r['input_file']).name, int(float(r['event_entry']))) for r in rows]
    missing = sorted(set(keys) - set(event_table))
    if missing:
        raise ValueError(f'events.csv lacks fiducial entries: {missing[:5]}')
    photon = four_vectors(
        [[float(r['g_px']), float(r['g_py']), float(r['g_pz'])] for r in rows],
        [float(r['g_E']) for r in rows])
    lepton = four_vectors(
        [[float(r['l_px']), float(r['l_py']), float(r['l_pz'])] for r in rows],
        [float(r['l_E']) for r in rows])
    b = four_vectors(
        [[float(r['b_px']), float(r['b_py']), float(r['b_pz'])] for r in rows],
        [float(r['b_E']) for r in rows])
    axis = np.asarray(
        [[float(event_table[key][f'thrust_{a}']) for a in 'xyz'] for key in keys])
    axis /= np.linalg.norm(axis, axis=1, keepdims=True)
    axis *= np.where(np.sum(axis * lepton[:, 1:], axis=1) >= 0.0, 1.0, -1.0)[:, None]
    truth_mcorr, truth_egstar = observables(photon, lepton, b, axis)
    return dict(photon=photon, lepton=lepton, b=b, axis=axis,
                truth_mcorr=truth_mcorr, truth_egstar=truth_egstar)


def signal_scan(data, design, rng, ntoys):
    smeared = smear(data['photon'], design, rng, ntoys)
    mcorr, egstar = observables(smeared, data['lepton'][None], data['b'][None], data['axis'][None])
    residual = egstar - data['truth_egstar'][None]
    quantiles = np.quantile(mcorr, [0.16, 0.5, 0.84])
    eq = np.quantile(residual, [0.16, 0.5, 0.84])
    return {
        'events': int(len(data['truth_egstar'])),
        'toys': int(ntoys),
        'egstar_residual_gev': {
            'median': float(eq[1]), 'half68': float((eq[2] - eq[0]) / 2.0)},
        'egstar_fiducial_efficiency': float(np.mean(egstar > 1.0)),
        'corrected_mass_gev': {
            'median': float(quantiles[1]), 'half68': float((quantiles[2] - quantiles[0]) / 2.0)},
        'corrected_mass_4p8_5p6_fraction': float(
            np.mean((mcorr >= 4.8) & (mcorr <= 5.6))),
        'truth_corrected_mass_gev': {
            'median': float(np.median(data['truth_mcorr'])),
            'half68': float((np.quantile(data['truth_mcorr'], 0.84)
                             - np.quantile(data['truth_mcorr'], 0.16)) / 2.0)},
    }


def load_neutral(path, meson_pdg):
    pairs = []
    with uproot.open(path) as source:
        arrays = source['events'].arrays(
            (PDG, BEGIN, END, LINK, *MOM), library='ak', how=dict)
    values = {name: arrays[name].to_list() for name in arrays}
    for pdgs, first, last, links, px, py, pz in zip(
            values[PDG], values[BEGIN], values[END], values[LINK],
            values[MOM[0]], values[MOM[1]], values[MOM[2]]):
        for index, pdg in enumerate(pdgs):
            if pdg != meson_pdg:
                continue
            daughters = links[first[index]:last[index]]
            photons = [j for j in daughters if pdgs[j] == 22]
            for a, b in zip(photons[0::2], photons[1::2]):
                p1 = np.array([np.sqrt(px[a] ** 2 + py[a] ** 2 + pz[a] ** 2),
                               px[a], py[a], pz[a]], dtype=float)
                p2 = np.array([np.sqrt(px[b] ** 2 + py[b] ** 2 + pz[b] ** 2),
                               px[b], py[b], pz[b]], dtype=float)
                pairs.append((p1, p2))
    if not pairs:
        raise ValueError(f'no {meson_pdg} -> gamma gamma pairs in {path}')
    return np.asarray(pairs)


def neutral_scan(pairs, design, window, rng, ntoys):
    first = smear(pairs[:, 0], design, rng, ntoys)
    second = smear(pairs[:, 1], design, rng, ntoys)
    mass = np.sqrt(np.maximum(
        0.0, (first[:, :, 0] + second[:, :, 0]) ** 2
        - np.sum((first[:, :, 1:] + second[:, :, 1:]) ** 2, axis=2)))
    inside = (mass >= window[0]) & (mass <= window[1])
    truth_mass = np.sqrt(np.maximum(0.0, (pairs[:, 0, 0] + pairs[:, 1, 0]) ** 2
                                    - np.sum((pairs[:, 0, 1:] + pairs[:, 1, 1:]) ** 2, axis=1)))
    q = np.quantile(mass, [0.16, 0.5, 0.84])
    truth_inside = (truth_mass >= window[0]) & (truth_mass <= window[1])
    return {
        'pairs': int(len(pairs)),
        'window_gev': list(window),
        'truth_window_fraction': float(np.mean(truth_inside)),
        'window_fraction': float(np.mean(inside)),
        'window_fraction_truth_inside': float(np.mean(inside[:, truth_inside])),
        'mass_gev': {'median': float(q[1]), 'half68': float((q[2] - q[0]) / 2.0)},
        'truth_mass_gev': {'median': float(np.median(truth_mass)),
                           'half68': float((np.quantile(truth_mass, 0.84)
                                            - np.quantile(truth_mass, 0.16)) / 2.0)},
    }


def figure(report, path):
    names = list(report['signal'])
    labels = [LABELS.get(n, n) for n in names]
    y = np.arange(len(names))
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.8))
    panels = (
        (axes[0, 0], [report['signal'][n]['egstar_residual_gev']['half68'] for n in names],
         r'$\sigma(E_\gamma^*)$ [GeV]', 'Photon rest-frame energy resolution'),
        (axes[0, 1], [100 * report['signal'][n]['egstar_fiducial_efficiency'] for n in names],
         r'fiducial efficiency [%]', r'$E_\gamma^*>1$ GeV after smearing'),
        (axes[1, 0], [report['signal'][n]['corrected_mass_gev']['half68'] for n in names],
         r'$m_{\rm corr}$ half-68 [GeV]', 'Corrected-mass width'),
    )
    for axis, values, xlabel, title in panels:
        axis.barh(y, values, color='#4c78a8', height=0.62)
        axis.set_yticks(y)
        axis.set_yticklabels(labels)
        axis.invert_yaxis()
        axis.set_xlabel(xlabel)
        axis.set_title(title, loc='left', fontsize=11)
        axis.set_xlim(0, max(values) * 1.15 if max(values) > 0 else 1)
        for index, value in enumerate(values):
            axis.text(value, index, f' {value:.3g}', va='center', fontsize=9)
    axis = axes[1, 1]
    width = 0.38
    pi0 = [100 * report['neutral']['pi0'][n]['window_fraction_truth_inside'] for n in names]
    eta = [100 * report['neutral']['eta'][n]['window_fraction_truth_inside'] for n in names]
    axis.barh(y - width / 2, pi0, height=width, label=r'$\pi^0$', color='#4c78a8')
    axis.barh(y + width / 2, eta, height=width, label=r'$\eta$', color='#f58518')
    axis.set_yticks(y)
    axis.set_yticklabels(labels)
    axis.invert_yaxis()
    axis.set_xlabel('truth pairs inside window [%]')
    axis.set_title('Resolved-pair veto acceptance', loc='left', fontsize=11)
    axis.set_xlim(0, 115)
    axis.legend(frameon=False, loc='lower right')
    fig.suptitle('Parametric ECAL response scan: same truth events in every design', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kinematics', type=Path, required=True)
    parser.add_argument('--events', type=Path, nargs='+', required=True)
    parser.add_argument('--pi0', type=Path, required=True)
    parser.add_argument('--eta', type=Path, required=True)
    parser.add_argument('--designs', type=Path,
                        default=HERE.parents[1] / 'config/calo_designs_v3.json')
    parser.add_argument('--toys', type=int, default=100)
    parser.add_argument('--seed', type=int, default=20261213)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--figure', type=Path, required=True)
    args = parser.parse_args()
    if args.toys < 1:
        parser.error('--toys must be positive')
    table = {d['name']: d for d in json.loads(args.designs.read_text())['designs']}
    missing = [name for name in DESIGNS if name not in table]
    if missing:
        parser.error(f'designs missing from {args.designs}: {missing}')
    signal = load_signal(args.kinematics, args.events)
    pi0 = load_neutral(args.pi0, 111)
    eta = load_neutral(args.eta, 221)
    rng = np.random.default_rng(args.seed)
    report = {
        'note': ('Paired truth-level ECAL scan. Photon energy and direction are smeared with the named '
                 'design parameters; lepton, signed reconstructed thrust axis and true B rest frame are '
                 'fixed. No shower merging, photon efficiency, reconstruction or BDT retraining. '
                 'Neutral windows use resolved truth pairs only. Not a detector simulation or a ranking.'),
        'seed': args.seed,
        'toys': args.toys,
        'inputs': {str(path): digest(path) for path in
                   (args.kinematics, *args.events, args.pi0, args.eta, args.designs)},
        'designs': {},
        'signal': {},
        'neutral': {'pi0': {}, 'eta': {}},
    }
    for name in DESIGNS:
        design = table[name]
        report['designs'][name] = {key: design.get(key) for key in
                                   ('stochastic', 'constant', 'electronics', 'angular',
                                    'angular_a', 'angular_b', 'angular_c', 'merge_mode',
                                    'merge_size', 'threshold_gev', 'note')}
        report['signal'][name] = signal_scan(signal, design, rng, args.toys)
        report['neutral']['pi0'][name] = neutral_scan(pi0, design, WINDOWS['pi0'], rng, args.toys)
        report['neutral']['eta'][name] = neutral_scan(eta, design, WINDOWS['eta'], rng, args.toys)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    figure(report, args.figure)
    print(json.dumps({name: {
        'egstar_half68_gev': report['signal'][name]['egstar_residual_gev']['half68'],
        'fiducial_efficiency': report['signal'][name]['egstar_fiducial_efficiency'],
        'mcorr_half68_gev': report['signal'][name]['corrected_mass_gev']['half68'],
        'pi0_window': report['neutral']['pi0'][name]['window_fraction_truth_inside'],
        'eta_window': report['neutral']['eta'][name]['window_fraction_truth_inside'],
    } for name in DESIGNS}, indent=2))


if __name__ == '__main__':
    main()
