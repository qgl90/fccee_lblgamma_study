#!/usr/bin/env python3
"""Export independent one-candidate-per-event mass/score templates for B+ -> l nu gamma."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from xgboost import XGBClassifier

from central_loose_report import count
from central_loose_task import CATALOG
from charged_bdt_pilot import FEATURES, INVARIANT_MASS_POLICY, get_table
from kinematics import B_MASS

# Include migration above the endpoint. Last bin is the overflow.
MASS_EDGES = np.array([0., 2., 3., 3.5, 4., 4.5, 4.8, 5.0, B_MASS, 5.6, 6., 7., 9., 15., np.inf])


def top_candidates(model, rows, source, n):
    name = Path(source).name
    eligible = []
    for r in rows:
        if r['input_file'] != name or count(r['event_entry']) >= n:
            raise ValueError(f'{source}: candidate provenance mismatch')
        if float(r['pass_same_hemi']) and float(r['pass_b_proxy']):
            eligible.append(r)
    best = {}
    if eligible:
        x = np.asarray([[float(r[k]) if r[k] else np.nan for k in FEATURES] for r in eligible], np.float32)
        x[~np.isfinite(x)] = np.nan
        for row, s in zip(eligible, model.predict_proba(x)[:, 1]):
            event = count(row['event_entry'])
            if event not in best or s > best[event][0]:
                best[event] = float(s), row
    return best


def selected_sources(a, metadata):
    jobs = [json.loads(x) for x in a.jobs.read_text().splitlines()]
    seen = {p for group in metadata['split_sources'].values() for p in group} | set(metadata['signal_sources'])
    central = set(CATALOG.read_text().splitlines())
    for j in jobs:
        source, n, rows = get_table(a.archive_root/j['dest_subdir']/'central_loose.tar.gz', policy=INVARIANT_MASS_POLICY)
        if source in seen or source not in central or (source, n) != (j['meta']['source'], j['meta']['requested']):
            raise ValueError(f'{source}: not an independent planned central input')
        seen.add(source)
        yield 'central', source, n, rows
    for flavour, path in zip(('e', 'mu'), a.signal):
        source, n, rows = get_table(path, policy=INVARIANT_MASS_POLICY)
        if source in seen or source in central:
            raise ValueError(f'{source}: not independent forced signal')
        seen.add(source)
        yield flavour, source, n, rows


def hist(rows, score_edges, threshold):
    x = np.asarray([(r['m_vis'], r['m_corr'], r['bdt_score'], r['hybrid_n_roots'], r['pass_neutral_veto_500'])
                    for r in rows], float).reshape(-1, 5)
    veto = x[:,4] == 1
    masks = {'top_candidate':np.ones(len(x), dtype=bool), 'veto500':veto, 'tight_bdt_veto500':veto & (x[:,2]>=threshold)}
    result = {}
    for name, mask in masks.items():
        subset = x[mask]
        h = np.histogram2d(subset[:,1], subset[:,2], bins=(MASS_EDGES, score_edges))[0].astype(int)
        counts = np.histogram(subset[:,0], bins=MASS_EDGES)[0]
        if h.sum() != len(subset) or counts.sum() != len(subset):
            raise ValueError('mass/score histogram did not close event counts')
        result[name] = dict(events=len(subset), m_vis=counts.tolist(), m_corr_vs_score=h.tolist(),
                            m_corr_range_4p8_5p6=int(((subset[:,1]>=4.8)&(subset[:,1]<5.6)).sum()),
                            m_corr_above_mass=int((subset[:,1]>B_MASS).sum()),
                            with_physical_root=int((subset[:,3]>0).sum()),
                            m_vis_median=float(np.median(subset[:,0])) if len(subset) else None,
                            m_corr_median=float(np.median(subset[:,1])) if len(subset) else None)
    return result


def plot(result, out):
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex='col', layout='constrained')
    edges = MASS_EDGES[:-1]
    for i, channel in enumerate(('e','mu')):
        for j, (var, label) in enumerate((('m_vis',r'$m_{\ell\gamma}$'), ('m_corr',r'$m_{\rm corr}$'))):
            ax = axes[i,j]
            for key, title in ((f'signal_fiducial_direct_{channel}','Signal, correct candidate'),
                               (f'central_{channel}',r'Central $Z\to b\bar b$')):
                h = result['templates'][key]['veto500']
                n = np.asarray(h[var] if j==0 else np.asarray(h['m_corr_vs_score']).sum(axis=1))
                if n.sum():
                    ax.stairs(n[:-1]/(n.sum()*np.diff(edges)),edges,label=title)
            if j==1:
                ax.axvline(B_MASS, color='0.5', linestyle='--', linewidth=1)
            ax.set(xlim=(0,12), xlabel=label+' [GeV]', ylabel='Fraction / GeV' if j==0 else '', title='electron' if i==0 else 'muon')
            if i==j==0:
                ax.legend(fontsize=8)
    fig.suptitle('Independent samples: same hemisphere, b proxy, 500 MeV veto; no BDT cut')
    fig.savefig(out/'mass_template_shapes.png',dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs', type=Path, required=True)
    p.add_argument('--archive-root', type=Path, required=True)
    p.add_argument('--signal', type=Path, nargs=2, required=True)
    p.add_argument('--truth', type=Path, required=True)
    p.add_argument('--model-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    meta = json.loads((a.model_dir/'report.json').read_text())
    if (meta['partner_policy'],tuple(meta['features'])) != (INVARIANT_MASS_POLICY,FEATURES):
        p.error('requires the corrected-mass model and matching feature order')
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir/'classifier.json')
    threshold = meta['threshold']
    score_edges = [0., .5, .9, .97, threshold, 1.]
    if not .97 < threshold < 1.:
        p.error('frozen threshold must exceed the diagnostic score-bin boundaries')
    truth = {}
    with a.truth.open() as f:
        for r in csv.DictReader(f):
            key = Path(r['input_file']).name,count(r['event_entry'])
            if key in truth:
                raise ValueError('more than one forced chain for one signal event')
            truth[key] = float(r['egamma_star']),count(r['b_index'])
    columns = ('input_file','event_entry','candidate_slot','candidates_in_event','channel','component','bdt_score',
               'm_vis','m_corr','hybrid_n_roots','pass_neutral_veto_500','mc_pair_class')
    rows_by_sample = {}
    denominators = Counter()
    a.out.mkdir(parents=True,exist_ok=True)
    input_paths = []
    with (a.out/'candidate_templates.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=columns)
        writer.writeheader()
        for sample, source, n, rows in selected_sources(a,meta):
            input_paths.append(source)
            name = Path(source).name
            denominators[sample+'_input'] += n
            if sample!='central':
                signal_truth = {ev:truth[name,ev] for ev in range(n)}
                denominators[sample+'_fiducial'] += sum(energy>1 for energy,_ in signal_truth.values())
            for entry,(score,r) in top_candidates(model,rows,source,n).items():
                channel = {11:'e',13:'mu'}[count(r['lepton_flavour'])]
                if sample=='central':
                    component = 'central'
                else:
                    eg,b = signal_truth[entry]
                    direct = (r['mc_pair_class']=='same_B_direct_photon' and r['mc_lepton_origin']=='b_hadron'
                              and count(r['mc_lepton_b_ancestor_index'])==b and sample==channel)
                    component = ('signal_fiducial_direct' if eg>1 else 'signal_nonfiducial_direct') if direct else 'signal_other_candidate'
                record = {k:r[k] for k in ('input_file','event_entry','candidate_slot','candidates_in_event',
                                           'm_vis','m_corr','hybrid_n_roots','pass_neutral_veto_500','mc_pair_class')}
                record.update(channel=channel,component=component,bdt_score=score)
                writer.writerow(record)
                rows_by_sample.setdefault(f'{component}_{channel}',[]).append(record)
    result = dict(mass_edges_gev=[float(e) if np.isfinite(e) else 'inf' for e in MASS_EDGES], score_edges=score_edges,
                  bdt_threshold=threshold, denominators=denominators,input_paths=input_paths,
                  templates={k:hist(rows_by_sample.get(k,[]),score_edges,threshold)
                             for component in ('central','signal_fiducial_direct','signal_nonfiducial_direct','signal_other_candidate')
                             for channel in ('e','mu') for k in (f'{component}_{channel}',)},
                  note='Broad same-hemisphere+b-proxy preselection, max-score candidate, optional veto; no root or mass cut. Signal components distinguished only after ranking. Unweighted MC templates, not final likelihood inputs; classifier already uses mass-related features.')
    (a.out/'mass_templates.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    plot(result,a.out)


if __name__=='__main__':
    main()
