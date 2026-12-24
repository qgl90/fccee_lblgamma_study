#!/usr/bin/env python3
"""Detector-folded differential signal feasibility for B+ -> l+ nu gamma.

This is a signal-only migration benchmark.  The same fiducial PHSP events are
reweighted by the declared finite-mass NLL model, photon energy and direction
are smeared with each named ECAL response, and the photon energy in the true B
rest frame and the photon-lepton opening angle in that frame are binned.  The
reference selected yields are taken from the frozen tight-BDT fit region; the
BDT acceptance is not differential in these variables, so the expected bin
counts are a shape benchmark, not a measurement prediction.
"""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calorimeter_resolution_scan import LABELS, DESIGNS, four_vectors, smear  # noqa: E402

E_EDGES = np.array([1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0])
COS_EDGES = np.array([-1.0, -0.6, -0.2, 0.2, 0.6, 1.0])
CHANNELS = ('e', 'mu')


def digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def rest_frame(p4, b):
    """Boost four-vectors to the B rest frame; p4 and b broadcast over events."""
    p4 = np.asarray(p4, dtype=float)
    b = np.asarray(b, dtype=float)
    beta = b[..., 1:] / b[..., 0, None]
    beta2 = np.sum(beta * beta, axis=-1)
    gamma = 1.0 / np.sqrt(np.maximum(1e-15, 1.0 - beta2))
    parallel = np.sum(p4[..., 1:] * beta, axis=-1)
    safe = np.where(beta2 > 1e-15, beta2, 1.0)
    space = p4[..., 1:] + (((gamma - 1.0) * parallel / safe)[..., None]
                           - (gamma * p4[..., 0])[..., None]) * beta
    energy = gamma * (p4[..., 0] - parallel)
    return np.concatenate([energy[..., None], space], axis=-1)


def unit(p3):
    p3 = np.asarray(p3, dtype=float)
    return p3 / np.maximum(1e-15, np.linalg.norm(p3, axis=-1, keepdims=True))


def weighted_hist(values, weights, edges):
    return np.histogram(values, bins=edges, weights=weights)[0]


def migration(truth, reco, edges, weights):
    """Truth-vs-reco migration matrix; rows are truth bins."""
    truth_hist = np.histogram(truth, bins=edges, weights=weights)[0]
    matrix = np.histogram2d(truth, reco, bins=(edges, edges), weights=weights)[0]
    rows = matrix.sum(axis=1)
    cols = matrix.sum(axis=0)
    normalized = np.divide(matrix, rows[:, None], out=np.zeros_like(matrix),
                           where=rows[:, None] > 0)
    purity = np.divide(np.diag(matrix), cols, out=np.zeros_like(cols), where=cols > 0)
    efficiency = np.divide(rows, truth_hist, out=np.zeros_like(rows), where=truth_hist > 0)
    return dict(truth=truth_hist.tolist(), matrix=matrix.tolist(),
                normalized=normalized.tolist(), purity=purity.tolist(),
                efficiency=efficiency.tolist(),
                off_diagonal_fraction=float(1.0 - np.trace(matrix) / matrix.sum())
                if matrix.sum() > 0 else 0.0)


def load(kinematics, weights_path, channel):
    lepton_pdg = {'e': 11, 'mu': 13}[channel]
    rows = []
    with Path(kinematics).open(newline='') as stream:
        for row in csv.DictReader(stream):
            if float(row['egamma_star']) > 1.0 and abs(int(row['lepton_pdg'])) == lepton_pdg:
                rows.append(row)
    weight = {}
    with Path(weights_path).open(newline='') as stream:
        for row in csv.DictReader(stream):
            key = (Path(row['input_file']).name, int(float(row['event_entry'])))
            weight[key] = float(row['partial_br_importance_weight'])
    w = np.array([weight[(Path(r['input_file']).name, int(float(r['event_entry']))) ] for r in rows])
    if not np.all(np.isfinite(w)) or np.any(w < 0.0):
        raise ValueError('invalid theory weights')
    photon = four_vectors([[float(r['g_px']), float(r['g_py']), float(r['g_pz'])] for r in rows],
                          [float(r['g_E']) for r in rows])
    lepton = four_vectors([[float(r['l_px']), float(r['l_py']), float(r['l_pz'])] for r in rows],
                          [float(r['l_E']) for r in rows])
    b = four_vectors([[float(r['b_px']), float(r['b_py']), float(r['b_pz'])] for r in rows],
                     [float(r['b_E']) for r in rows])
    return dict(rows=rows, weights=w, photon=photon, lepton=lepton, b=b,
                truth_e=np.array([float(r['egamma_star']) for r in rows]),
                truth_cos=np.array([float(r['cos_theta_gamma_lep']) for r in rows]))


def reference_yields(path, channel):
    report = json.loads(Path(path).read_text())
    target = None
    for region in report['regions'][channel]:
        if (region['mass_gev'][0] == 4.8
                and abs(region['score_min'] - 0.9869818091392517) < 1e-9):
            target = region
    if target is None:
        raise ValueError(f'no tight reference region for {channel}')
    return target


def run(data, design, design_table, reference, toys, rng):
    smeared = smear(data['photon'], design_table[design], rng, toys)
    # The photon rest-frame energy uses the true B; the opening angle is
    # measured in the same B rest frame after smearing.
    b = data['b'][None]
    lepton_rest = rest_frame(data['lepton'][None], b)
    photon_rest = rest_frame(smeared, b)
    dot = np.sum(unit(photon_rest[..., 1:]) * unit(lepton_rest[..., 1:]), axis=-1)
    cos = np.clip(dot, -1.0, 1.0)
    # E* from the same boosted photon; b is already the true B.
    energy = photon_rest[..., 0]
    reco_e = energy.mean(axis=0)
    reco_cos = cos.mean(axis=0)
    result = {'migration': migration(data['truth_e'], reco_e, E_EDGES, data['weights'])}
    result['reco_e_star'] = reco_e.tolist()
    result['reco_cos'] = reco_cos.tolist()
    result['toys'] = int(toys)
    # Shape-only expected counts at the frozen reference selected yield.
    total = float(reference['signal'])
    reco_frac = weighted_hist(reco_e, data['weights'], E_EDGES) / np.sum(data['weights'])
    expected = total * reco_frac
    result['reference_selected_signal'] = total
    result['reference_signal_mc'] = int(reference['signal_mc'])
    result['expected_counts_e_bins'] = expected.tolist()
    result['expected_relative_uncertainty_e_bins'] = [
        float(1.0 / np.sqrt(n)) if n > 0 else None for n in expected]
    return result


def figure(report, path):
    names = list(report['designs'])
    labels = [LABELS.get(n, n) for n in names]
    y = np.arange(len(names))
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.8))
    for axis, title, key in ((axes[0], 'E* diagonal purity', 'purity'),
                             (axes[1], 'opening-angle diagonal purity', 'purity')):
        pass
    e_purity = [np.mean(report['designs'][n]['migration']['purity']) for n in names]
    e_off = [report['designs'][n]['migration']['off_diagonal_fraction'] for n in names]
    e_unc = [np.nanmean([u for u in report['designs'][n]['expected_relative_uncertainty_e_bins']
                         if u is not None]) for n in names]
    for axis, values, xlabel, title, color in (
            (axes[0], e_purity, 'mean diagonal purity', 'E* bin purity', '#4c78a8'),
            (axes[1], e_off, 'off-diagonal fraction', 'E* migration', '#f58518'),
            (axes[2], e_unc, 'mean relative uncertainty', 'Asimov bin error', '#54a24b')):
        axis.barh(y, values, color=color, height=0.62)
        axis.set_yticks(y)
        axis.set_yticklabels(labels)
        axis.invert_yaxis()
        axis.set_xlim(0, max(1.05, max(values) * 1.12))
        axis.set_xlabel(xlabel)
        axis.set_title(title, loc='left', fontsize=11)
        for index, value in enumerate(values):
            axis.text(value, index, f' {value:.3f}', va='center', fontsize=8.5)
    fig.suptitle('Detector-folded differential signal benchmark: theory-weighted PHSP, named ECAL response',
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kinematics', type=Path, required=True)
    parser.add_argument('--weights', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--designs', type=Path,
                        default=HERE.parents[1] / 'config/calo_designs_v3.json')
    parser.add_argument('--channel', choices=CHANNELS, required=True)
    parser.add_argument('--toys', type=int, default=100)
    parser.add_argument('--seed', type=int, default=20261213)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--figure', type=Path, required=True)
    args = parser.parse_args()
    if args.toys < 1:
        parser.error('--toys must be positive')
    data = load(args.kinematics, args.weights, args.channel)
    design_table = {d['name']: d for d in json.loads(args.designs.read_text())['designs']}
    missing = [name for name in DESIGNS if name not in design_table]
    if missing:
        raise ValueError(f'missing designs: {missing}')
    reference = reference_yields(args.reference, args.channel)
    reference['signal'] = reference['signal']
    rng = np.random.default_rng(args.seed + (0 if args.channel == 'e' else 1000))
    report = {'channel': args.channel, 'toys': args.toys, 'events': int(len(data['rows'])),
              'inputs': {'kinematics': str(args.kinematics), 'weights': str(args.weights),
                         'reference': str(args.reference),
                         'kinematics_sha256': digest(args.kinematics),
                         'weights_sha256': digest(args.weights)},
              'bins': {'e_star_gev': E_EDGES.tolist(), 'cos_gamma_lep': COS_EDGES.tolist()},
              'reference_region': reference, 'designs': {}}
    for design in DESIGNS:
        one = run(data, design, design_table, reference, args.toys, rng)
        # The angle migration is a second one-dimensional histogram.
        smeared = smear(data['photon'], design_table[design], np.random.default_rng(args.seed + 7), args.toys)
        b = data['b'][None]
        lepton_rest = rest_frame(data['lepton'][None], b)
        photon_rest = rest_frame(smeared, b)
        cos = np.clip(np.sum(unit(photon_rest[..., 1:]) * unit(lepton_rest[..., 1:]), axis=-1), -1, 1)
        reco_cos = cos.mean(axis=0)
        truth_cos = np.histogram(data['truth_cos'], bins=COS_EDGES, weights=data['weights'])[0]
        reco_hist = np.histogram(reco_cos, bins=COS_EDGES, weights=data['weights'])[0]
        one['cos_migration'] = migration(data['truth_cos'], reco_cos, COS_EDGES, data['weights'])
        one['cos_migration']['reco'] = reco_hist.tolist()
        one['cos_migration']['overall_efficiency'] = (
            float(np.histogram(reco_cos, bins=COS_EDGES, weights=data['weights'])[0].sum()
                  / truth_cos.sum()) if truth_cos.sum() else 0.0)
        report['designs'][design] = one
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    figure(report, args.figure)
    print(json.dumps({n: {'events': report['events'],
                          'e_purity': float(np.mean(report['designs'][n]['migration']['purity'])),
                          'cos_purity': float(np.mean(report['designs'][n]['cos_migration']['purity']))}
                      for n in report['designs']}, indent=2))


if __name__ == '__main__':
    main()
