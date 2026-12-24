#!/usr/bin/env python3
"""Summarise high-stat exclusive B+ backgrounds and make the score figure."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2

MODES = dict(bplus2pi0lnu=r'$\pi^0\ell\nu$', bplus2etalnu=r'$\eta\ell\nu$',
             bplus2d0lnu=r'$D^0\ell\nu$', bplus2dst0lnu=r'$D^{*0}\ell\nu$')


def upper95(n):
    return 0.5 * chi2.ppf(0.95, 2 * (n + 1))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--templates', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_highstat_templates_20261224.json'))
    p.add_argument('--out', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_highstat_20261224.json'))
    p.add_argument('--figure', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_highstat_scores_20261224.png'))
    a = p.parse_args()
    d = json.loads(a.templates.read_text())
    me = np.asarray([x if x != 'inf' else np.inf for x in d['mass_edges_gev']], float)
    se = np.asarray(d['score_edges'], float)
    th = d['bdt_threshold']
    mi = np.where((me[:-1] >= 4.8) & (me[1:] <= 5.6))[0]
    si = np.where(se[:-1] >= th)[0]
    out = dict(source=str(a.templates), bdt_threshold=th, mass_window=[4.8, 5.6],
               n_bu=d['n_bu'], normalisation=d['normalisation'], note=d['note'], samples={})
    curves = {}
    for name, label in MODES.items():
        s = d['samples'][name]
        n = 0
        exp = 0.0
        for fl in ('e', 'mu'):
            c = np.asarray(s['templates'][fl]['pass']['counts'])[np.ix_(mi, si)]
            e = np.asarray(s['templates'][fl]['pass']['expected'])[np.ix_(mi, si)]
            n += int(c.sum()); exp += float(e.sum())
        # Score curve in the tight mass window; score-bin lower edges.
        cscore = np.zeros(len(se) - 1, dtype=np.int64)
        for fl in ('e', 'mu'):
            cscore += np.asarray(s['templates'][fl]['pass']['counts'])[np.ix_(mi, np.arange(len(se) - 1))].sum(axis=0)
        curves[name] = cscore
        out['samples'][name] = dict(label=label, generated=s['generated'], bf=s['bf'],
                                    pdg_id=s['pdg_id'], selected_all=s['selected_events'],
                                    tight_counts=n, expected_yield=exp,
                                    mc_sigma=d['n_bu'] * s['bf'] * np.sqrt(n) / s['generated'],
                                    upper95=d['n_bu'] * s['bf'] * upper95(n) / s['generated'],
                                    zero_selected=n == 0)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=2) + '\n')
    fig, ax = plt.subplots(figsize=(7.2, 4.4), constrained_layout=True)
    thresholds = np.array([0.5, 0.9, 0.95, 0.97, th, 0.99, 0.999])
    for name, label in MODES.items():
        c = curves[name]
        selected = [int(c[se[:-1] >= t].sum()) for t in thresholds]
        ax.plot(thresholds, selected, marker='o', ms=3.5, lw=1.4, label=label)
    ax.axvline(th, color='0.25', ls='--', lw=1, label='frozen tight score')
    ax.set_xlabel('BDT score threshold')
    ax.set_ylabel('selected events in 4.8--5.6 GeV')
    ax.set_xlim(0.45, 1.0)
    ax.set_xticks([0.5, 0.7, 0.9, 0.95, 0.99])
    ax.tick_params(axis='x', labelsize=8)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    fig.savefig(a.figure, dpi=160)
    plt.close(fig)
    print(json.dumps({k: dict(tight=v['tight_counts'], expected=v['expected_yield'], upper=v['upper95']) for k, v in out['samples'].items()}, indent=2))


if __name__ == '__main__':
    main()
