#!/usr/bin/env python3
"""Visualize the expected event counts used to assess the charged-channel fit."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from fit_charged_rates import BACKGROUND, COMPONENT, FLAVOURS


def plot(signal, central, output):
    templates = signal['signal_templates']
    mass = [0., 3., 4.8, 5.6, 7., 15., 'inf']
    score = [0., .9, .97, templates['bdt_threshold'], 1.]
    if any(templates[k] != central[k] for k in ('mass_edges_gev', 'score_edges')):
        raise ValueError('signal and central axes disagree')
    im, ib = (np.searchsorted([edges.index(v) for v in coarse], np.arange(len(edges)-1), side='right')-1
              for edges, coarse in ((templates['mass_edges_gev'], mass), (templates['score_edges'], score)))
    n = np.zeros((2,3,len(mass)-1,len(score)-1), dtype=np.int64)
    raw = np.zeros((2,len(mass)-1,len(score)-1), dtype=np.int64)
    signal_cells = np.zeros_like(raw, dtype=float)
    for ch, region, label, i, j, events in central['fit_counts']:
        if region == 'pass':
            n[FLAVOURS.index(ch),COMPONENT[label],im[i],ib[j]] += events
    for r in templates['components']:
        if r['region'] == 'pass':
            ch = FLAVOURS.index(r['selected_flavour'])
            np.add.at(signal_cells[ch], np.ix_(im,ib), np.asarray(r['expected']))
            np.add.at(raw[ch], np.ix_(im,ib), np.asarray(r['raw_events']))
    expected = n*(signal['zbb_exposure']/central['processed'])
    labels = ('Same-B neutral meson', 'Fragmentation photon', 'Other Z → bb', 'Fiducial signal incl. wrong pairs')
    assert len(BACKGROUND)==len(labels)-1
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.1), layout='constrained')
    xlabels = (('0–3','3–4.8','4.8–5.6','5.6–7','7–15','≥15'),
               ('<0.9','0.9–0.97',f'0.97–{score[3]:.5f}',f'≥{score[3]:.5f}'))
    titles = ('Corrected mass [GeV], tight BDT', 'BDT score, 4.8–5.6 GeV')
    for c in range(len(FLAVOURS)):
        for j, ax in enumerate(axes[c]):
            b = expected[c,:,:, -1] if j==0 else expected[c,:,2,:]
            s = signal_cells[c,:, -1] if j==0 else signal_cells[c,2,:]
            x = np.arange(len(s))
            bottom = np.zeros_like(s)
            for k, label in enumerate(labels[:-1]):
                ax.bar(x, b[k], bottom=bottom, color=f'C{k}', label=label)
                bottom += b[k]
            ax.plot(x[s>0], s[s>0], 'ko', label=labels[-1])
            ax.set(yscale='log', xticks=x, xticklabels=xlabels[j], xlabel=titles[j],
                   ylabel=f"{('Electron','Muon')[c]}: events / bin")
            ax.grid(axis='y', alpha=.2)
    handles, names = axes[0,0].get_legend_handles_labels()
    fig.legend(handles, names, loc='outside upper center', ncol=4, fontsize=8.5)
    fig.savefig(output, dpi=160)
    plt.close(fig)
    band = {}
    for i,ch in enumerate(FLAVOURS):
        s = float(signal_cells[i,2,-1]); b = float(expected[i,:,2,-1].sum())
        band[ch] = dict(signal=s, signal_mc=int(raw[i,2,-1]), central=b,
                        central_by_component=dict(zip(BACKGROUND,n[i,:,2,-1].tolist())),
                        signal_fraction=s/(s+b))
    return band


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('signal', type=Path)
    p.add_argument('central', type=Path)
    p.add_argument('--figure', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    a = p.parse_args()
    signal, central = [json.loads(x.read_text()) for x in (a.signal,a.central)]
    band = plot(signal, central, a.figure)
    a.summary.write_text(json.dumps(band, indent=2, allow_nan=False)+'\n')


if __name__=='__main__':
    main()
