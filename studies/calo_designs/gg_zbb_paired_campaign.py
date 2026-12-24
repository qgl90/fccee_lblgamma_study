#!/usr/bin/env python3
"""Combine verified same-event Zbb chunk reports; never treat a missing chunk as zero."""
import argparse
from collections import Counter
import json
from pathlib import Path
import tarfile

from scipy.stats import binomtest

from gg_zbb_paired_gate import fraction

ARMS = ('reference', 'alternative')


def aggregate(root, first, chunks, normalisation):
    total = 0
    inputs = None
    generated_hashes = set()
    tables = {s: Counter() for s in ('pre', 'post')}
    arms = {a: Counter() for a in ARMS}
    components = {a: {} for a in ARMS}
    for seed in range(first, first + chunks):
        path = root / f'chunk_{seed:09d}' / 'paired.tar.gz'
        with tarfile.open(path, mode='r:gz') as archive:
            def member(name):
                with archive.extractfile(name) as handle:
                    return handle.read()

            gen = dict(line.split('=', 1) for line in member('generated.txt').decode().splitlines())
            if gen.get('scenario', 'inclusive') != 'inclusive':
                raise ValueError(f'{path}: inclusive normalization is not valid for an enriched sample')
            n = int(gen['events'])
            if n < 1 or int(gen['seed']) != seed:
                raise ValueError(f'{path}: wrong seed or event count')
            proof = member('inputs.sha256').decode().splitlines()
            hep = proof[-1].split()
            if len(hep) != 2 or hep[1] != 'common.hepmc' or hep[0] in generated_hashes:
                raise ValueError(f'{path}: missing or repeated generated-event checksum')
            generated_hashes.add(hep[0])
            gate = json.loads(member('scored/tight_gate.json'))
            score = json.loads(member('scored/scoring.json'))
        if gate['generated_events'] != n or score['events'] != n:
            raise ValueError(f'{path}: inconsistent generated denominator')
        identity = (gate['selection'], score['model_sha256'], score['veto_windows_gev'], proof[:-1])
        if inputs is None:
            inputs = identity
        elif inputs != identity:
            raise ValueError(f'{path}: different card, executable, model or selection')
        for s, table in tables.items():
            local = gate['paired'][s]['table']
            if sum(local.values()) != n:
                raise ValueError(f'{path}: paired denominator mismatch')
            table.update(local)
        for a in ARMS:
            arm = gate['arms'][a]
            for s in tables:
                selected = arm[f'events_{s}_veto']['k']
                pair = gate['paired'][s]['table']
                if selected != pair['both'] + pair[f'{a}_only']:
                    raise ValueError(f'{path}: {a} arm and paired counts disagree at {s} veto')
                arms[a][f'candidates_{s}_veto'] += arm[f'candidates_{s}_veto']
                arms[a][f'events_{s}_veto'] += selected
            for name, counts in arm['components'].items():
                components[a].setdefault(name, Counter()).update(counts)
        total += n

    def stage(s):
        table = tables[s]
        n_ref = table['both'] + table['reference_only']
        n_alt = table['both'] + table['alternative_only']
        n_diff = table['reference_only'] + table['alternative_only']
        return dict(table=table, exact_mcnemar_p=float(binomtest(table['reference_only'], n_diff, .5).pvalue) if n_diff else 1.,
                    event_fraction_reference=fraction(n_ref, total), event_fraction_alternative=fraction(n_alt, total))

    projection = {}
    for name, counts in arms.items():
        projection[name] = {**counts, 'diagnostic_components': components[name]}
        for s in tables:
            projection[name][f'model_candidates_{s}_veto'] = normalisation * counts[f'candidates_{s}_veto'] / total
            upper = fraction(counts[f'events_{s}_veto'], total)['upper90_one_sided']
            projection[name][f'model_selected_events_{s}_veto_upper90'] = normalisation * upper
    return dict(generated_events=total, first_seed=first, chunks=chunks, selection=inputs[0],
                model_sha256=inputs[1], veto_windows_gev=inputs[2], simulated_Zbb_normalisation=normalisation,
                arms=projection, paired={s: stage(s) for s in tables},
                note='Inclusive generator-model projection, not a physical continuum estimate. Diagnostic components are not subtracted.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('--first-seed', type=int, required=True)
    p.add_argument('--chunks', type=int, required=True)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    if args.chunks < 1 or args.first_seed < 1:
        p.error('positive chunk count and first seed required')
    norm = json.loads((Path(__file__).resolve().parents[2] / 'config/radiative_bf_reference.json').read_text())
    result = aggregate(args.root, args.first_seed, args.chunks, norm['N_Z'] * norm['B_Zbb'])
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
