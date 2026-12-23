#!/usr/bin/env python3
"""Combine disjoint central loose-scan chunks and project only the stated selection."""
import argparse
from collections import Counter
from contextlib import contextmanager
import csv
import json
from pathlib import Path
import tarfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import binomtest

from central_loose_task import CATALOG


@contextmanager
def inputs(path):
    if path.is_dir():
        yield lambda name: (path / name).read_text()
    else:
        with tarfile.open(path, 'r:gz') as archive:
            def member(name):
                with archive.extractfile('./' + name) as stream:
                    return stream.read().decode()
            yield member


def count(s):
    # Older pilot CSVs serialize table dtypes as float even for counts.
    v = float(s)
    if v < 0 or not v.is_integer():
        raise ValueError(f'expected integer count, got {s!r}')
    return int(v)


NON_VETO_CUTS = ('pass_same_hemi', 'pass_b_proxy', 'pass_egstar',
                 'pass_mvis', 'pass_mcorr', 'pass_iso')


def veto_ablation(rows):
    stages = (dict(events=set(), pairs=Counter()), dict(events=set(), pairs=Counter()))
    origins = Counter()
    for row in rows:
        if not all(float(row[k]) for k in NON_VETO_CUTS):
            continue
        pair_class = row['mc_pair_class']
        selected = bool(float(row['pass_pi0veto']))
        for stage in stages if selected else stages[:1]:
            stage['events'].add(row['event_entry'])
            stage['pairs'][pair_class] += 1
        if selected:
            origins[pair_class, row['mc_lepton_origin'], row['mc_photon_origin']] += 1
    return [dict(events=len(stage['events']), pairs_by_class=dict(stage['pairs'])) for stage in stages], origins


def summarize(paths, total_zbb):
    files = {}
    cuts = Counter()
    configuration = None
    composition = Counter()
    comp_events = Counter()
    veto_events = [0, 0]
    veto_pairs = [Counter(), Counter()]
    selected_origins = Counter()
    full = 0
    catalogue = set(CATALOG.read_text().splitlines()) if total_zbb is not None else None
    for p in paths:
        with inputs(p) as get:
            m = json.loads(get('manifest.json'))
            if catalogue is not None and m['input']['path'] not in catalogue:
                raise ValueError(f'{p}: only central inclusive inputs may be projected; use --diagnostic-only')
            if configuration is None:
                configuration = m['configuration']
            elif m['configuration'] != configuration:
                raise ValueError(f'{p}: cuts or detector-input settings differ')
            flow = list(csv.DictReader(get('cutflow_event.csv').splitlines()))
            n = count(next(r['n_pass'] for r in flow if r['selection'] == 'processed events (denominator)'))
            file_rows = csv.DictReader(get('events.csv').splitlines())
            ids = {(r['input_file'], r['event_entry']) for r in file_rows}
            paths_in_chunk = {f for f, _ in ids}
            if len(ids) != n or len(paths_in_chunk) != 1 or paths_in_chunk.intersection(files):
                raise ValueError(f'{p}: overlapping input file or inconsistent denominator')
            files[paths_in_chunk.pop()] = n
            full += n
            for row in flow:
                if '(cumulative)' in row['selection']:
                    cuts[row['selection']] += count(row['n_pass'])
            selected = 0
            for row in csv.DictReader(get('composition.csv').splitlines()):
                if row['set'] == 'selected' and row.get('basis', 'events') == 'events':
                    pairs = count(row['n_pairs'])
                    selected += pairs
                    composition[row['mc_pair_class']] += pairs
                    comp_events[row['mc_pair_class']] += count(row['n_events'])
            if selected != m['counts']['pairs_pass_all']:
                raise ValueError(f'{p}: composition does not account for every selected pair')
            (before, after), origins = veto_ablation(csv.DictReader(get('candidates.csv').splitlines()))
            selected_origins.update(origins)
            if after['events'] != m['counts']['events_pass_all'] or sum(after['pairs_by_class'].values()) != selected:
                raise ValueError(f'{p}: veto ablation does not reproduce the full selection')
            for i, stage in enumerate((before, after)):
                veto_events[i] += stage['events']
                veto_pairs[i].update(stage['pairs_by_class'])
    if not full or not cuts:
        raise ValueError('no readable events or cumulative cuts')
    cutflow = []
    prev = full
    for cut, n in cuts.items():
        if n > prev:
            raise ValueError(f'{cut} is not nested in the previous cut')
        row = dict(cut=cut, events=n, conditional=n/prev if prev else None, cumulative=n/full)
        if total_zbb is not None:
            ci = binomtest(n, full).proportion_ci(confidence_level=.90)
            row.update(theoretical_run_events_at_this_loose_cut=total_zbb*n/full,
                       statistical_90_interval_events=[total_zbb*ci.low,total_zbb*ci.high])
        cutflow.append(row)
        prev = n
    return dict(processed=full, inputs=files, cutflow=cutflow, selected_pairs=dict(composition),
                selected_events_with_class=dict(comp_events), Zbb_exposure=total_zbb,
                configuration=configuration,
                selected_pair_origins=[dict(pair_class=pair_class, lepton_origin=lepton,
                                            photon_origin=photon, pairs=n)
                                       for (pair_class, lepton, photon), n in selected_origins.most_common()],
                pi0_veto_ablation={name: dict(events=veto_events[i], pairs_by_class=dict(veto_pairs[i]))
                                   for i, name in enumerate(('without_veto', 'with_veto'))},
                note='Selected event classes can overlap, pairs are correlated within an event. Projections extrapolate this loose selection to the stated exposure under central generator and IDEA; not final yields.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs', type=Path, nargs='+')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--diagnostic-only', action='store_true', help='allow forced samples without an inclusive projection')
    a = p.parse_args()
    norm = json.loads((Path(__file__).resolve().parents[2] / 'config/radiative_bf_reference.json').read_text())
    result = summarize(a.inputs, None if a.diagnostic_only else norm['N_Z'] * norm['B_Zbb'])
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out/'loose_report.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    tally = result['selected_pairs']
    if tally:
        labels = sorted(tally, key=tally.get)
        f, ax = plt.subplots(figsize=(7, 2.7), layout='constrained')
        bars = ax.barh([n.replace('_',' ') for n in labels], [tally[n] for n in labels])
        ax.bar_label(bars, padding=3)
        ax.margins(x=.15)
        ax.set_xlabel('Selected lepton–photon pairs (not independent events)')
        sample = 'Loose diagnostic' if a.diagnostic_only else 'Loose central Z→bb̄'
        ax.set_title(f"{sample} composition — {result['processed']:,} input events")
        f.savefig(a.out/'composition.png', dpi=160)
        plt.close(f)


if __name__ == '__main__':
    main()
