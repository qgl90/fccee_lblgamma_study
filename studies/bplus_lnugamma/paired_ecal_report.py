#!/usr/bin/env python3
"""Compare charged loose selections only after exact generator-event closure."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys

from scipy.stats import binomtest
import uproot

from central_loose_report import NON_VETO_CUTS, count

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'calo_designs'))
from gg_zbb_paired_score import same_generated_events


def read_arm(path):
    manifest = json.loads((path / 'manifest.json').read_text())
    selected = {gate: set() for gate in ('no_veto', 'with_veto', 'veto_tagged', 'same_B_pi0_with_veto')}
    tally = {gate: Counter() for gate in selected}
    n = manifest['input']['events_read']
    if not (manifest['input']['entry_start'] == 0 and manifest['input']['entry_stop'] == n == manifest['input']['num_entries'] and n > 0):
        raise ValueError(f'{path}: require the complete paired chunk')
    name = Path(manifest['input']['path']).name
    with (path / 'candidates.csv').open() as stream:
        for row in csv.DictReader(stream):
            entry = count(row['event_entry'])
            if entry >= n or row['input_file'] != name:
                raise ValueError(f'{path}: candidate provenance mismatch at entry {entry}')
            no_veto = all(float(row[k]) for k in NON_VETO_CUTS)
            with_veto = no_veto and bool(float(row['pass_pi0veto']))
            if with_veto != bool(float(row['pass_all'])):
                raise ValueError(f'{path}: veto ablation does not reproduce baseline at entry {entry}')
            if not no_veto:
                continue
            label = row['mc_pair_class']
            gates = ['no_veto', 'with_veto' if with_veto else 'veto_tagged']
            if with_veto and label == 'same_B_pi0':
                gates.append('same_B_pi0_with_veto')
            for gate in gates:
                selected[gate].add(entry)
                tally[gate][label] += 1
    return manifest, selected, tally


def compare(reference, fine):
    rm, r, rc = read_arm(reference)
    fm, f, fc = read_arm(fine)
    if rm['configuration'] != fm['configuration'] or rm['code']['sha256'] != fm['code']['sha256']:
        raise ValueError('selection differs across arms')
    rp, fp = (Path(m['input']['path']) for m in (rm, fm))
    if rp.samefile(fp):
        raise ValueError('reference and fine arms are the same input')
    n = rm['input']['events_read']
    with uproot.open(rp) as rt, uproot.open(fp) as ft:
        same_generated_events((rt['events'], ft['events']), n)
    gates = {}
    for gate, lhs in r.items():
        rhs = f[gate]
        lost, gained = len(lhs - rhs), len(rhs - lhs)
        gates[gate] = dict(reference=len(lhs), fine=len(rhs), both=len(lhs & rhs), reference_only=lost,
                           fine_only=gained, paired_p=binomtest(gained, lost+gained).pvalue if lost+gained else None,
                           reference_pairs=rc[gate], fine_pairs=fc[gate])
    return dict(generated_in_common=n, reference=str(rp), fine=str(fp), configuration=rm['configuration'],
                gates=gates, note='Switching only ECAL tower granularity in a native Pythia control. No conversion or shower-separation model; not a central Winter2023 projection.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference', type=Path)
    p.add_argument('fine', type=Path)
    p.add_argument('--out', required=True, type=Path)
    a = p.parse_args()
    a.out.write_text(json.dumps(compare(a.reference, a.fine), indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
