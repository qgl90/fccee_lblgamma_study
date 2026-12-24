#!/usr/bin/env python3
"""Build a tagged missing-mass branch from central_loose candidates + FEI tags.

The signal-side object is the selected ``central_loose`` lepton+photon
candidate.  The tag side is a reconstructed hadronic B candidate from
``fei_tag_pilot.py``.  The tagged missing four-momentum is

    p_miss = (sqrt(s), 0, 0, 0) - p_tag - p_lepton - p_photon

and the tag mass constraint replaces the tag energy by
``sqrt(|p_tag|^2 + m_B^2)`` in a second variant.

The tag candidate is required to be opposite to the signal thrust hemisphere
and not to share the signal lepton or photon.  No truth label is used to choose
the tag in ``--tag-mode best``.  ``--tag-mode truth`` is an oracle diagnostic
only; it selects the truth-matched FEI candidate and must not be presented as
an analysis result.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

M_B = 5.27934
M_E = 0.00051099895
M_MU = 0.1056583755
SQRT_S = 91.188


def f(row, key, default=0.0):
    try:
        value = float(row.get(key, ''))
    except (TypeError, ValueError):
        return default
    return value if math.isfinite(value) else default


def truthy(value):
    return str(value).strip().lower() in ('1', '1.0', 'true')


def indices(value):
    return {int(float(x)) for x in str(value or '').split(';') if x.strip()}


def p4_from_e_eta_phi(energy, eta, phi):
    pt = energy / math.cosh(eta)
    return np.asarray((energy, pt * math.cos(phi), pt * math.sin(phi),
                       pt * math.sinh(eta)), dtype=float)


def p4_lepton(row):
    mass = M_E if int(float(row.get('lepton_flavour', 11))) == 11 else M_MU
    p = f(row, 'lepton_p')
    pt = f(row, 'lepton_pt')
    eta = f(row, 'lepton_eta')
    phi = f(row, 'lepton_phi')
    # p and pt carry the reconstructed track; use the mass shell only for E.
    px, py, pz = pt * math.cos(phi), pt * math.sin(phi), pt * math.sinh(eta)
    energy = math.sqrt(max(p * p + mass * mass, 0.0))
    return np.asarray((energy, px, py, pz), dtype=float)


def p4_photon(row):
    return p4_from_e_eta_phi(f(row, 'photon_e'), f(row, 'photon_eta'),
                             f(row, 'photon_phi'))


def mass2(p4):
    return float(p4[0] * p4[0] - np.dot(p4[1:], p4[1:]))


def quantiles(values):
    values = np.asarray([v for v in values if v is not None and math.isfinite(v)],
                        dtype=float)
    if not len(values):
        return {'n': 0}
    lo, med, hi = np.percentile(values, [16, 50, 84])
    return {'n': int(len(values)), 'q16': float(lo), 'median': float(med),
            'q84': float(hi), 'central68_half_width': float((hi - lo) / 2.0)}


def read_fei(path_candidates, path_events):
    tags = defaultdict(list)
    for row in csv.DictReader(path_candidates.open()):
        row['_track_indices'] = indices(row.get('track_indices'))
        row['_photon_indices'] = indices(row.get('photon_indices'))
        row['_e'] = f(row, 'e')
        row['_px'] = f(row, 'px')
        row['_py'] = f(row, 'py')
        row['_pz'] = f(row, 'pz')
        tags[int(float(row['event_entry']))].append(row)
    events = {}
    for row in csv.DictReader(path_events.open()):
        events[int(float(row['event_entry']))] = row
    return tags, events


def choose_tag(tags, signal_indices, axis_signal, mode):
    candidates = []
    for tag in tags:
        if tag['_track_indices'] & signal_indices:
            continue
        if tag['_photon_indices'] & signal_indices:
            continue
        p = np.asarray((tag['_px'], tag['_py'], tag['_pz']), dtype=float)
        if np.dot(p, axis_signal) >= 0.0:
            continue
        if mode == 'truth' and not truthy(tag.get('truth_matched_tag', 0)):
            continue
        candidates.append(tag)
    if not candidates:
        return None
    return min(candidates, key=lambda t: abs(f(t, 'mass') - M_B))


def one(candidates_path, events_path, fei_candidates_path, fei_events_path,
        direct, mode, require_mcorr):
    if mode == 'hemisphere':
        tags, fei_events = {}, {}
    else:
        tags, fei_events = read_fei(fei_candidates_path, fei_events_path)
    events = {int(float(r['event_entry'])): r
              for r in csv.DictReader(events_path.open())}
    rows = list(csv.DictReader(candidates_path.open()))
    base = [
        r for r in rows
        if truthy(r.get('pass_same_hemi', 0)) and truthy(r.get('pass_egstar', 0))
        and truthy(r.get('pass_mvis', 0)) and truthy(r.get('pass_pi0veto', 0))
        and truthy(r.get('pass_iso', 0))
        and (not require_mcorr or truthy(r.get('pass_mcorr', 0)))
    ]
    if direct:
        base = [r for r in base if r.get('mc_pair_class') == 'same_B_direct_photon']

    out = []
    for r in base:
        event = int(float(r['event_entry']))
        if event not in events:
            continue
        ev = events[event]
        hemi = int(float(r.get('hemi', 0)))
        axis = np.asarray([f(ev, 'thrust_x'), f(ev, 'thrust_y'),
                           f(ev, 'thrust_z')], dtype=float)
        axis /= max(np.linalg.norm(axis), 1e-12)
        axis_signal = axis if hemi else -axis
        sig_indices = {int(float(r['lepton_rp_index'])),
                       int(float(r['photon_rp_index']))}
        if mode == 'hemisphere':
            other = 1 - hemi
            tag = {
                '_e': f(ev, f'e_hemi{other}'),
                '_px': f(ev, f'px_hemi{other}'),
                '_py': f(ev, f'py_hemi{other}'),
                '_pz': f(ev, f'pz_hemi{other}'),
                '_track_indices': set(), '_photon_indices': set(),
                'truth_matched_tag': 0,
            }
        else:
            tag = choose_tag(tags.get(event, []), sig_indices, axis_signal, mode)
        lepton, photon = p4_lepton(r), p4_photon(r)
        base_row = {
            'event_entry': event,
            'lepton_flavour': int(float(r.get('lepton_flavour', 11))),
            'tag_mode': mode,
            'm_corr': f(r, 'm_corr'),
            'm_miss2_event': f(r, 'm_miss2_event'),
            'tagged': int(tag is not None),
            'tag_mass': None, 'tag_truth_matched': None,
            'tag_miss2': None, 'tag_miss2_mB': None,
            'tag_miss': None, 'tag_miss_mB': None,
        }
        if tag is not None:
            tag_p = np.asarray((tag['_e'], tag['_px'], tag['_py'], tag['_pz']),
                               dtype=float)
            tag_m = math.sqrt(max(mass2(tag_p), 0.0))
            p_tag_mB = np.asarray((math.sqrt(max(np.dot(tag_p[1:], tag_p[1:])
                                               + M_B * M_B, 0.0)),
                                   tag_p[1], tag_p[2], tag_p[3]), dtype=float)
            pz = np.asarray((SQRT_S, 0.0, 0.0, 0.0), dtype=float)
            visible = lepton + photon
            miss = pz - tag_p - visible
            miss_mB = pz - p_tag_mB - visible if mode != 'hemisphere' else None
            base_row.update({
                'tag_mass': tag_m,
                'tag_truth_matched': int(truthy(tag.get('truth_matched_tag', 0))),
                'tag_miss2': mass2(miss),
                'tag_miss2_mB': mass2(miss_mB) if miss_mB is not None else None,
                'tag_miss': math.sqrt(max(mass2(miss), 0.0)),
                'tag_miss_mB': (math.sqrt(max(mass2(miss_mB), 0.0))
                                if miss_mB is not None else None),
            })
        out.append(base_row)

    n_base = len(out)
    tagged = [r for r in out if r['tagged']]
    truth_tagged = [r for r in tagged if r['tag_truth_matched']]
    return {
        'tag_mode': mode,
        'direct_truth_filter': bool(direct),
        'require_mcorr': bool(require_mcorr),
        'base_candidates': n_base,
        'tagged_candidates': len(tagged),
        'tag_fraction': len(tagged) / n_base if n_base else None,
        'tag_truth_matched_candidates': len(truth_tagged),
        'tag_purity': (None if mode == 'hemisphere'
                       else (len(truth_tagged) / len(tagged) if tagged else None)),
        'tag_mass': quantiles([r['tag_mass'] for r in tagged]),
        'm_corr_base': quantiles([r['m_corr'] for r in out]),
        'm_corr_tagged': quantiles([r['m_corr'] for r in tagged]),
        'tag_miss2_tagged': quantiles([r['tag_miss2'] for r in tagged]),
        'tag_miss2_mB_tagged': quantiles([r['tag_miss2_mB'] for r in tagged]),
        'tag_miss_tagged': quantiles([r['tag_miss'] for r in tagged]),
        'tag_miss_mB_tagged': quantiles([r['tag_miss_mB'] for r in tagged]),
        'rows': out,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--candidates', type=Path, required=True)
    ap.add_argument('--events', type=Path, required=True)
    ap.add_argument('--fei-candidates', type=Path)
    ap.add_argument('--fei-events', type=Path)
    ap.add_argument('--label', required=True)
    ap.add_argument('--direct', action='store_true')
    ap.add_argument('--tag-mode', choices=('best', 'truth', 'hemisphere'),
                    default='best')
    ap.add_argument('--require-mcorr', action='store_true')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--csv', type=Path, required=True)
    args = ap.parse_args()
    if args.tag_mode != 'hemisphere' and (not args.fei_candidates
                                          or not args.fei_events):
        ap.error('--fei-candidates and --fei-events are required for FEI modes')
    report = one(args.candidates, args.events, args.fei_candidates,
                 args.fei_events, args.direct, args.tag_mode, args.require_mcorr)
    report['label'] = args.label
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    fields = ['event_entry', 'lepton_flavour', 'tag_mode', 'm_corr',
              'm_miss2_event', 'tagged', 'tag_mass', 'tag_truth_matched',
              'tag_miss2', 'tag_miss2_mB', 'tag_miss', 'tag_miss_mB']
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(report['rows'])
    print(json.dumps({k: v for k, v in report.items() if k != 'rows'}, indent=2))


if __name__ == '__main__':
    main()
