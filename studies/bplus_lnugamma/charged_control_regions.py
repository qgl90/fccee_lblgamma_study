#!/usr/bin/env python3
"""Summarize the tight-band signal and neutral-tag control yields from frozen fit inputs."""

import argparse
import json
from pathlib import Path

import numpy as np

from fit_charged_rates import BACKGROUND, COMPONENT, FLAVOURS, REGIONS


def summarize(signal, central):
    templates = signal['signal_templates']
    if any(templates[k] != central[k] for k in ('mass_edges_gev', 'score_edges')):
        raise ValueError('signal and central templates use different bins')
    mass = [0., 3., 4.8, 5.6, 'inf']
    score = [0., .9, .97, templates['bdt_threshold'], 1.]
    im, ib = (np.searchsorted([edges.index(v) for v in coarse], np.arange(len(edges)-1), side='right')-1
              for edges, coarse in ((templates['mass_edges_gev'], mass), (templates['score_edges'], score)))
    shape = (2, 2, len(mass)-1, len(score)-1)
    sig = np.zeros((*shape, 2))
    bkg = np.zeros((*shape, 6), dtype=np.int64)
    for c in templates['components']:
        g, r, v = (FLAVOURS.index(c['generated_flavour']), FLAVOURS.index(c['selected_flavour']),
                   REGIONS.index(c['region']))
        np.add.at(sig[r, v, :, :, g], np.ix_(im, ib), np.asarray(c['expected']))
    for ch, region, component, m, b, n in central['fit_counts']:
        r, v = FLAVOURS.index(ch), REGIONS.index(region)
        bkg[r, v, im[m], ib[b], 3*r+COMPONENT[component]] += n
    weight = signal['zbb_exposure']/central['processed']
    channels = {}
    for c, ch in enumerate(FLAVOURS):
        rows = {}
        for r, region in enumerate(REGIONS):
            components = bkg[c, r, 2, -1, 3*c:3*c+3].astype(float)*weight
            signal_yield = float(sig[:, r, 2, -1, c].sum())
            total = float(components.sum())
            rows[region] = dict(
                signal=signal_yield,
                background_total=total,
                background_by_component=dict(zip(BACKGROUND, components.tolist())),
                signal_fraction=signal_yield/(signal_yield+total),
            )
        channels[ch] = rows
    transfer = {}
    for ch in FLAVOURS:
        p, n = channels[ch]['pass'], channels[ch]['neutral_tag']
        transfer[ch] = dict(
            signal=n['signal']/p['signal'] if p['signal'] else None,
            background=n['background_total']/p['background_total'] if p['background_total'] else None,
        )
    return dict(
        mass_band_gev=[4.8, 5.6],
        score_min=templates['bdt_threshold'],
        processed=central['processed'],
        job_coverage=[central['jobs_used'], central['jobs_total']],
        weight=weight,
        channels=channels,
        transfer_neutral_tag_over_pass=transfer,
        note='Expected Asimov yields in the tight corrected-mass and BDT band. No observed data. '
             'The neutral-tag region is the mixed control sample; component fractions are truth-level labels.',
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('signal', type=Path)
    parser.add_argument('central', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    signal, central = [json.loads(path.read_text()) for path in (args.signal, args.central)]
    result = summarize(signal, central)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for ch, rows in result['channels'].items():
        p, n = rows['pass'], rows['neutral_tag']
        print(f'{ch}: pass S/(S+B)={p["signal_fraction"]:.4%}, '
              f'neutral-tag S/(S+B)={n["signal_fraction"]:.4%}, '
              f'background transfer={result["transfer_neutral_tag_over_pass"][ch]["background"]:.3f}')


if __name__ == '__main__':
    main()
