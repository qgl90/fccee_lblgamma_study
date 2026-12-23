#!/usr/bin/env python3
"""Build the tagged-missing-mass comparison snapshot and figure."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'outputs/studies/bplus_lnugamma/tagged_missing_mass_tagstat_10k'
DATA = ROOT / 'docs/data'
FIGS = ROOT / 'studies/bplus_lnugamma/figures'
DATA.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)


def load(path):
    return json.loads(path.read_text())


def strip(report):
    return {k: v for k, v in report.items() if k != 'rows'}


def histogram_csv(path, column):
    values = []
    for row in csv.DictReader(path.open()):
        if str(row.get('tagged', '0')) not in ('1', '1.0'):
            continue
        value = row.get(column, '')
        if value not in ('', None):
            try:
                x = float(value)
            except ValueError:
                continue
            if np.isfinite(x):
                values.append(x)
    return np.asarray(values, dtype=float)


def main():
    fit_e_tight = load(BASE / 'fit_signal_e_th0.9_float.json')
    fit_mu_tight = load(BASE / 'fit_signal_mu_th0.9_float.json')
    fit_e_loose = load(BASE / 'fit_signal_e_th0.0_float.json')
    fit_mu_loose = load(BASE / 'fit_signal_mu_th0.0_float.json')
    hemi_e = strip(load(BASE / 'signal_e_hemi.json'))
    hemi_mu = strip(load(BASE / 'signal_mu_hemi.json'))
    hemi_zbb = strip(load(BASE / 'zbb_hemi.json'))
    fei_e_best = strip(load(BASE / 'signal_e_best.json'))
    fei_mu_best = strip(load(BASE / 'signal_mu_best.json'))
    fei_e_truth = strip(load(BASE / 'signal_e_truth.json'))
    fei_mu_truth = strip(load(BASE / 'signal_mu_truth.json'))
    fei_zbb = strip(load(BASE / 'zbb_best.json'))
    snapshot = {
        'generated_utc': '2026-12-13',
        'question': 'Can a tag-side reconstructed B and missing mass replace the corrected-mass fit?',
        'samples': {
            'signal_e': '10,000 forced B+ -> e+ nu gamma PHSP decays, IDEA Delphes',
            'signal_mu': '10,000 forced B+ -> mu+ nu gamma PHSP decays, IDEA Delphes',
            'background': '10,000 Winter2023 IDEA Z->bb events',
        },
        'hemisphere_tag': {
            'signal_e': hemi_e, 'signal_mu': hemi_mu, 'zbb': hemi_zbb,
        },
        'fei_tag': {
            'signal_e_best': fei_e_best, 'signal_mu_best': fei_mu_best,
            'signal_e_truth': fei_e_truth, 'signal_mu_truth': fei_mu_truth,
            'zbb_best': fei_zbb,
        },
        'fit_same_events': {
            'bdt_0p9_float_background': {
                'signal_e': fit_e_tight, 'signal_mu': fit_mu_tight,
            },
            'no_bdt_float_background': {
                'signal_e': fit_e_loose, 'signal_mu': fit_mu_loose,
            },
        },
        'interpretation': {
            'fei_partial_tag': 'The FEI truth-matched tag candidate is only a partial B reconstruction. '
                               'For signal it leaves m_miss around 55-60 GeV, so the FEI tag cannot close '
                               'the event without a full exclusive tag.',
            'hemisphere_tag': 'The opposite hemisphere is complete by construction but carries the '
                              'recoil/fragmentation activity; the tagged m_miss peak is broad (11 GeV '
                              'signal median) and the corrected mass has the sharper signal.',
            'fit_status': 'The 10k Zbb sample has 11 events after BDT > 0.9 and none at the frozen '
                          'tight threshold. The quoted fit is a shape comparison at the same selected '
                          'events, not a replacement for the frozen corrected-mass fit.',
            'current_corrected_fit': 'Full 436M-event corrected-mass fit: 3.26% (e), 2.67% (mu) local '
                                     'fixed-MC errors; finite Zbb MC 148%/121%.',
        },
    }
    (DATA / 'bplus_lnugamma_tagged_missing_mass_20261213.json').write_text(
        json.dumps(snapshot, indent=2, allow_nan=False) + '\n')

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.2), constrained_layout=True)
    bins_corr = np.linspace(2.0, 8.0, 41)
    bins_tag = np.linspace(0.0, 60.0, 41)
    for row, (ch, label) in enumerate((('signal_e', 'B+ -> e+ nu gamma'),
                                       ('signal_mu', 'B+ -> mu+ nu gamma'))):
        sig = histogram_csv(BASE / f'{ch}_hemi.csv', 'm_corr')
        bkg = histogram_csv(BASE / 'zbb_hemi.csv', 'm_corr')
        sig_t = histogram_csv(BASE / f'{ch}_hemi.csv', 'tag_miss')
        bkg_t = histogram_csv(BASE / 'zbb_hemi.csv', 'tag_miss')
        for col, (a, b, bins, xlabel, title) in enumerate((
                (sig, bkg, bins_corr, r'$m_{\rm corr}$ [GeV]', 'Corrected mass'),
                (sig_t, bkg_t, bins_tag, r'$m_{\rm miss}$ (opposite hemisphere) [GeV]',
                 'Tagged missing mass'))):
            ax = axes[row, col]
            ax.hist(a, bins=bins, density=True, histtype='step', lw=1.8,
                    color='#1f77b4', label=label)
            ax.hist(b, bins=bins, density=True, histtype='step', lw=1.8,
                    color='#d62728', label='Z -> bb')
            ax.set_xlabel(xlabel)
            ax.set_ylabel('normalised')
            ax.set_title(title, fontsize=10)
            ax.grid(alpha=0.2)
            if col == 0:
                ax.legend(frameon=False, fontsize=8)
    fig.suptitle('Tagged missing mass vs corrected mass: 10k tag-statistics samples (base selection)',
                 fontsize=11)
    fig.savefig(DATA / 'bplus_lnugamma_tagged_missing_mass_20261213.png', dpi=150)
    fig.savefig(FIGS / 'bplus_lnugamma_tagged_missing_mass_20261213.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    main()
