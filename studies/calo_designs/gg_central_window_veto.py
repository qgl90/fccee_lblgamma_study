#!/usr/bin/env python3
"""Apply the frozen observable photon partner veto to the central tight window."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import math
import sys

import uproot

from gg_central_window_truth import REPO, REGIONS, tally

sys.path.insert(0, str(REPO/'studies/mva'))
from gg_pi0_veto import partners, read_event

from matplotlib import pyplot as plt

COHORTS = ('Nonphysical B⁰→K⁰γ record', 'Genuine B→γγ (signal)', 'Remaining MC background')


def cohort(row):
    for decay in row['direct_b_decays']:
        daughters = sorted(abs(p) for p in decay['daughter_pdgs'])
        if abs(decay['pdg']) == 511 and daughters == [22, 311]:
            return COHORTS[0]
        if abs(decay['pdg']) in (511, 531) and daughters == [22, 22] and decay['n_selected_direct_photons'] == 2:
            return COHORTS[1]
    return COHORTS[2]


def count_cohorts(rows, weight):
    spectra = {name: [] for name in COHORTS}
    for row in rows:
        spectra[cohort(row)].append(4*weight if row['kind'] == 'zbb_slice' else weight)
    return {name: dict(raw_candidates=len(v), frozen_model_candidates=sum(v),
                       mc_stat_error=math.hypot(*v)) for name, v in spectra.items()}


def plot(path, stages):
    fig, ax = plt.subplots(figsize=(8, 3.2), layout='constrained')
    for k, (key, label) in enumerate((('before','Before veto'), ('after_both','After π⁰/η veto'))):
        bars = ax.barh([i+(k-.5)*.34 for i in range(len(COHORTS))],
                       [stages[key][c]['raw_candidates'] for c in COHORTS],
                       height=.32, label=label)
        ax.bar_label(bars, padding=4)
    ax.set_yticks(range(len(COHORTS)), COHORTS)
    ax.invert_yaxis()
    ax.set_xlabel('Raw selected candidates (one per event here)')
    ax.margins(x=.16)
    ax.legend(frameon=False)
    ax.set_title('Central Z→bb̄ • 5.179–5.467 GeV • BDT > 0.9995')
    fig.savefig(path, dpi=175)
    plt.close(fig)

def score_file(job):
    path, rows, windows = job
    with uproot.open(path) as f:
        tree = f['events']
        for r in rows:
            event = read_event(tree, r['input_entry'])
            pair_partners = partners(event, *r['reco_indices'])
            r['neutral_veto'] = [tag for tag, t in (('pi0', .2), ('eta', 1.))
                                 if any(e > t and windows[tag][0] < m < windows[tag][1]
                                        for es, masses in pair_partners for e, m in zip(es,masses))]
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('replay', type=Path)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--plot', type=Path)
    p.add_argument('--workers', type=int, default=12)
    args = p.parse_args()
    replay = json.loads(args.replay.read_text())
    weights = json.loads((REPO/'docs/data/gg_sm_reach_20261212.json').read_text())['inputs']
    configs = json.loads((REPO/'docs/data/gg_pi0_veto_designs_angular_20261206.json').read_text())['configs']
    windows = configs['idea_delphes|tower (closure)']['windows_gev']
    groups = defaultdict(list)
    for row in replay['rows']:
        groups[row['source_edm4hep']].append(row)
    jobs = [(path, rows, windows) for path, rows in groups.items()]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = [r for group in pool.map(score_file, jobs) for r in group]
    cohorts = {}
    regions = {}
    for name, (lo, hi) in REGIONS.items():
        baseline = [r for r in rows if lo <= r['mass_gev'] <= hi]
        stages = dict(before=baseline,
                      after_pi0=[r for r in baseline if 'pi0' not in r['neutral_veto']],
                      after_eta=[r for r in baseline if 'eta' not in r['neutral_veto']],
                      after_both=[r for r in baseline if not r['neutral_veto']])
        weight = weights['zbb_weight_per_candidate']
        regions[name] = {stage: tally(selected, weight) for stage, selected in stages.items()}
        cohorts[name] = {stage: count_cohorts(selected, weight) for stage, selected in stages.items()}
    args.out.write_text(json.dumps(dict(windows_gev=windows, partial=replay['partial'], regions=regions,
                                        diagnostic_cohorts=cohorts,
                                        rows=rows), indent=2, allow_nan=False)+'\n')
    if args.plot:
        plot(args.plot, cohorts['union'])


if __name__ == '__main__':
    main()
