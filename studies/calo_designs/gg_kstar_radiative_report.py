#!/usr/bin/env python3
"""Reduce enriched K*0 gamma only; never scale the forced raw population as inclusive Zbb."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import tarfile

from scipy.stats import beta

from gg_zbb_paired_gate import fraction

ARMS = ('reference', 'alternative')
SAMPLE = 'bd_kst_k0pi0_gamma'
MATCHED_PI0 = {'kst_rad_plus_one_pi0_photon', 'kst_rad_plus_merged_pi0'}
ENDPOINT_GEV = 5.27963 - .497611  # m(B0) - m(K0)


def plot_mass(path, counts, limits, score_min, total):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np

    edges = np.linspace(*limits, 51)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True, layout='constrained')
    for arm, ax in zip(ARMS, axes):
        ax.axvspan(5.179, 5.467, color='grey', alpha=.16, label='tight mass window')
        ax.axvline(ENDPOINT_GEV, color='grey', linestyle=':', label=r'$m_{B^0}-m_{K^0}$')
        for topology, colour in [('matched', 'C0'), ('other', 'C1')]:
            for stage, line in [('pre', '--'), ('post', '-')]:
                y = [counts[arm, topology, stage, b] for b in range(50)]
                label = 'radiative + pion photon(s)' if topology == 'matched' else 'other / mixed pairs'
                ax.stairs(y, edges, color=colour, linestyle=line, label=f'{label}, {stage}-veto')
        ax.set(title=arm.capitalize(), xlabel=r'Reconstructed $m_{\gamma\gamma}$ [GeV]')
    axes[0].set_ylabel('Proposal-weighted candidates per bin (not a yield)')
    axes[1].legend(fontsize=7)
    fig.suptitle(f'Physical B⁰ → K*⁰γ, K*⁰ → K⁰π⁰ · {total:,} forced events · BDT > {score_min:g}')
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run(paths, score_min, mass_limits, norm, plot=None, *, compatible_exporters=()):
    attempts = 0
    total = 0
    seeds = set()
    generator_hashes = set()
    max_vertex_residual = max_event_residual = 0.
    rejected_events = rejected_weight = 0
    exporters = set()
    fixed_inputs = None
    roster = Counter()
    event_counts = {arm: {stage: Counter() for stage in ('pre', 'post')} for arm in ARMS}
    candidate_counts = {arm: {stage: Counter() for stage in ('pre', 'post')} for arm in ARMS}
    paired = Counter()
    spectrum = Counter()
    for path in paths:
        with tarfile.open(path, mode='r:gz') as archive:
            def text(name):
                with archive.extractfile(name) as stream:
                    return stream.read().decode()

            def table(name):
                return csv.DictReader(text(name).splitlines())

            meta = dict(ln.split('=',1) for ln in text('generated.txt').splitlines())
            gen = json.loads(text('common.hepmc.summary.json'))
            if gen.get('schema') != 'gg_write_radiative_hepmc/2':
                raise ValueError(f'{path}: invalidated exporter; require four-momentum-validated generation')
            closure = gen['four_momentum_closure']
            if not (0 <= closure['max_forced_vertex_residual_gev'] <= 2e-4 and
                    0 <= closure['max_stable_event_residual_gev'] <= 1e-2):
                raise ValueError(f'{path}: invalid generator four-momentum closure')
            max_vertex_residual = max(max_vertex_residual, closure['max_forced_vertex_residual_gev'])
            max_event_residual = max(max_event_residual, closure['max_stable_event_residual_gev'])
            checksums = {}
            for line in text('inputs.sha256').splitlines():
                digest, file = line.split(maxsplit=1)
                name = Path(file).name
                if name in checksums:
                    raise ValueError(f'{path}: repeated checksum input {name}')
                checksums[name] = digest
            event_hash = checksums.pop('common.hepmc')
            if event_hash in generator_hashes:
                raise ValueError(f'{path}: repeated generated events')
            generator_hashes.add(event_hash)
            exporter = checksums['gg_write_radiative_hepmc']
            exporters.add(exporter)
            if compatible_exporters:
                if exporter not in compatible_exporters:
                    raise ValueError(f'{path}: exporter is not in the approved compatibility set')
                del checksums['gg_write_radiative_hepmc']
            settings = (checksums, json.loads(text('scored/scoring.json'))['model_sha256'])
            if fixed_inputs is not None and settings != fixed_inputs:
                raise ValueError(f'{path}: detector/generator inputs or BDT differ')
            fixed_inputs = settings
            seed = int(meta['seed'])
            if meta['scenario'] != SAMPLE or gen['seed'] != seed or seed in seeds:
                raise ValueError(f'{path}: invalid or repeated enriched seed')
            seeds.add(seed)
            ids = [r['event_id'] for r in table('scored/roster.csv')]
            weights = list(table('common.hepmc.weights.csv'))
            if not len(ids) == len(set(ids)) == len(weights) == gen['retained'] == int(meta['events']):
                raise ValueError(f'{path}: event rosters do not match')
            invalid = gen.get('rejected_global_closure_events', 0)
            invalid_weight = gen.get('rejected_global_closure_multiplicity', 0)
            if not 0 <= invalid <= invalid_weight or gen['attempts'] != gen['retained'] + gen['no_signal_candidate_events'] + invalid:
                raise ValueError(f'{path}: invalid generator rejection accounting')
            rejected_events += invalid
            rejected_weight += invalid_weight
            strata = {}
            for index, (event, row) in enumerate(zip(ids, weights), start=1):
                m, kaon = int(row['eligible_multiplicity']), int(row['k0_state'])
                if index != int(row['event']) or m < 1 or kaon not in (130, 310):
                    raise ValueError(f'{path}: malformed event proposal row')
                strata[event] = (m, kaon)
            if sum(m for m,_ in strata.values()) != gen['multiplicity_total']:
                raise ValueError(f'{path}: inconsistent proposal correction')
            attempts += gen['attempts']
            total += len(ids)
            roster.update(strata.values())
            selected = {}
            for arm in ARMS:
                events = defaultdict(set)
                for cand in table(f'scored/{arm}.csv'):
                    event = cand['event_id']
                    m, kaon = strata[event]
                    mass, score = float(cand['mass_gev']), float(cand['score'])
                    if not (mass_limits[0] <= mass <= mass_limits[1] and score > score_min):
                        continue
                    stages = ('pre','post') if cand['veto_pass']=='1' else ('pre',)
                    if plot is not None:
                        topology = 'matched' if cand['component'] in MATCHED_PI0 else 'other'
                        mass_bin = min(49, int((mass-mass_limits[0]) * 50 / (mass_limits[1]-mass_limits[0])))
                    for stage in stages:
                        events[stage].add(event)
                        candidate_counts[arm][stage][(kaon, cand['component'])] += m
                        if plot is not None:
                            spectrum[arm, topology, stage, mass_bin] += m
                for stage in ('pre','post'):
                    event_counts[arm][stage].update(strata[e] for e in events[stage])
                selected[arm] = events['post']
            paired.update('both' if e in selected['reference'] and e in selected['alternative'] else
                          'reference_only' if e in selected['reference'] else 'alternative_only' if e in selected['alternative'] else
                          'neither' for e in ids)

    normalisation = norm['N_Z'] * norm['B_Zbb'] * norm['modes']['B0_Kst0gamma']['value'] / 3.
    scale = normalisation / attempts
    # For zero successes, P(0) <= exp(-sum(n*p)) <= exp(-sum(m*n*p)/max(m)).
    # The latter gives an exact conservative test conditional on observed strata.
    zero_bound = -math.log(.1) * max(m for m,_ in roster) * scale
    arms = {}
    for arm in ARMS:
        stages = {}
        for stage in ('pre','post'):
            evt, cand = event_counts[arm][stage], candidate_counts[arm][stage]
            # Bonferroni bound across disjoint proposal strata, conditional on the
            # observed stratum populations. Excluded generator events are separate.
            alpha = .1 / len(roster)
            upper_weight = sum(m*n*(1. if evt[m,k] == n else beta.isf(alpha, evt[m,k]+1, n-evt[m,k]))
                               for (m,k), n in roster.items())
            stages[stage] = dict(
                model_events=scale * sum(m*k for (m,_), k in evt.items()),
                model_events_upper90_conditional_on_proposal_mix=scale * upper_weight,
                model_events_zero_survivor_bound90=None if evt else zero_bound,
                raw_selected_events=sum(evt.values()),
                event_efficiency_given_proposal_stratum=[dict(multiplicity=m, kaon_pdg=kaon, **fraction(evt[m,kaon], n))
                                                         for (m,kaon), n in sorted(roster.items())],
                model_candidates_by_kaon_and_component=[dict(kaon_pdg=kaon, component=tag,
                    multiplicity_weighted_rows=k, model_candidates=scale*k)
                    for (kaon,tag),k in sorted(cand.items())])
        arms[arm] = stages
    if plot is not None:
        plot_mass(plot, spectrum, mass_limits, score_min, total)
    return dict(scenario=SAMPLE, inclusive_generator_attempts=attempts, retained=total, seeds=sorted(seeds),
                normalisation=normalisation, score_min=score_min, mass_limits=mass_limits,
                exporter_sha256=sorted(exporters),
                rejected_global_closure_events=rejected_events,
                rejected_global_closure_model_events_max=scale * rejected_weight,
                four_momentum_closure=dict(max_forced_vertex_residual_gev=max_vertex_residual,
                                           max_stable_event_residual_gev=max_event_residual),
                paired_post_raw={k:paired[k] for k in ('both','reference_only','alternative_only','neither')}, arms=arms,
                caveat='Only this physical template. Neutral K* branching is the isospin 1/3 approximation; it has a correlated uncertainty. Remove its overlap with the inclusive sample before adding. Zero survivors do not imply zero background; see conditional upper limits.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archives', nargs='+', type=Path)
    p.add_argument('--score-min', default=.9995, type=float)
    p.add_argument('--mass-window', default=(5.179,5.467), nargs=2, type=float)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--mass-plot', type=Path)
    p.add_argument('--compatible-exporter', action='append', default=[], metavar='SHA256',
                   help='approved compatible exporter checksum; repeat for each version')
    a = p.parse_args()
    if a.mass_window[0] >= a.mass_window[1]:
        p.error('mass window must be increasing')
    norm = json.loads((Path(__file__).resolve().parents[2] / 'config/radiative_bf_reference.json').read_text())
    result = run(a.archives, a.score_min, a.mass_window, norm, a.mass_plot,
                 compatible_exporters=a.compatible_exporter)
    a.out.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
