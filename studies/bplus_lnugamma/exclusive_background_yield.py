#!/usr/bin/env python3
"""Expected tight-band yields of exclusive B+ semileptonic backgrounds.

The forced decay files generate e and mu 1:1.  The PDG branching fractions are
for the sum over lepton flavour; under the equal-flavour proposal the expected
yield is N_Bu * BF * n_pass / n_generated.  This is a named normalisation
scenario, not a measurement of the e/mu ratio.  D0 and D*0 are reported
separately and are never summed: D*0 -> D0 pi0/gamma feed-down overlaps the
exclusive D0 sample.
"""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2
from xgboost import XGBClassifier

MODES = {
    'bplus2pi0lnu': dict(label=r'$\pi^0\ell\nu$', bf=7.80e-5, bf_text='(7.80+-0.27)E-5', pdg='S041.417'),
    'bplus2etalnu': dict(label=r'$\eta\ell\nu$', bf=3.5e-5, bf_text='(3.5+-0.4)E-5', pdg='S041.327'),
    'bplus2rho0lnu': dict(label=r'$\rho^0\ell\nu$', bf=1.58e-4, bf_text='(1.58+-0.11)E-4', pdg='S041.174'),
    'bplus2omegalnu': dict(label=r'$\omega\ell\nu$', bf=1.19e-4, bf_text='(1.19+-0.09)E-4', pdg='S041.173'),
    'bplus2d0lnu': dict(label=r'$D^0\ell\nu$', bf=2.21e-2, bf_text='(2.21+-0.06)E-2', pdg='S041.145'),
    'bplus2dst0lnu': dict(label=r'$D^{*0}\ell\nu$', bf=5.53e-2, bf_text='(5.53+-0.22)E-2', pdg='S041.146'),
}
THRESHOLDS = np.array([0.5, 0.9, 0.95, 0.98, 0.9869818, 0.995, 0.999, 0.9995, 0.9999])


def score_table(path, model, features):
    rows = list(csv.DictReader(open(path)))
    scored = []
    for r in rows:
        if float(r['pass_all'] or 0) != 1 or float(r['pass_neutral_veto_500'] or 0) != 1:
            continue
        x = np.asarray([[float(r[k]) if r[k] else np.nan for k in features]], np.float32)
        scored.append((r['event_entry'], r['lepton_flavour'], float(model.predict_proba(x)[0, 1])))
    # One candidate per event: the fitting template also takes the best score.
    best = {}
    for event, flavour, score in scored:
        if event not in best or score > best[event][0]:
            best[event] = (score, flavour)
    return scored, best


def poisson_upper95(n):
    return 0.5 * chi2.ppf(0.95, 2 * (n + 1))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--candidate-root', type=Path, default=Path('outputs/studies/bplus_lnugamma/background_current_selection_1k'))
    p.add_argument('--model-dir', type=Path, default=Path('outputs/studies/bplus_lnugamma/corrected_mass500_v4/model'))
    p.add_argument('--generated', type=int, default=1000)
    p.add_argument('--threshold', type=float, default=0.9869818)
    p.add_argument('--n-z', type=float, default=6.0e12)
    p.add_argument('--b-zbb', type=float, default=0.15)
    p.add_argument('--f-u', type=float, default=0.4)
    p.add_argument('--out', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_background_1k_20261213.json'))
    p.add_argument('--figure', type=Path, default=Path('docs/data/bplus_lnugamma_exclusive_background_scores_20261213.png'))
    a = p.parse_args()
    meta = json.loads((a.model_dir / 'report.json').read_text())
    features = meta['features']
    model = XGBClassifier(n_jobs=1)
    model.load_model(a.model_dir / 'classifier.json')
    n_bu = 2 * a.n_z * a.b_zbb * a.f_u
    result = dict(
        n_bu=n_bu, generated_per_mode=a.generated, bdt_threshold=a.threshold,
        normalisation_scenario='equal e/mu proposal; PDG BF is the lepton-summed value',
        note='Forced-decay MC is a background-shape and efficiency probe, not a physical yield by itself.',
        overlap='D0 and D*0 are reported separately; D*0 -> D0 pi0/gamma overlaps the exclusive D0 sample.',
        missing_channels=['B+ -> tau+ nu_tau', 'B+ -> pi+ pi- l+ nu (nonresonant)', 'D** and D(*) pi l nu feed-down', 'inclusive charmless semileptonic'],
        modes={})
    score_curves = {}
    for name, info in MODES.items():
        path = a.candidate_root / name / 'candidates.csv'
        scored, best = score_table(path, model, features)
        n_e = sum(1 for score, fl in best.values() if score >= a.threshold and fl == '11.0')
        n_mu = sum(1 for score, fl in best.values() if score >= a.threshold and fl == '13.0')
        n = n_e + n_mu
        expected = n_bu * info['bf'] * n / a.generated
        sigma_mc = n_bu * info['bf'] * np.sqrt(n) / a.generated
        upper = n_bu * info['bf'] * poisson_upper95(n) / a.generated
        result['modes'][name] = dict(
            label=info['label'], pdg_id=info['pdg'], bf=info['bf'], bf_text=info['bf_text'],
            generated=a.generated, pass_veto=len(best), tight_e=n_e, tight_mu=n_mu, tight_total=n,
            efficiency=n / a.generated,
            expected_yield=expected, expected_mc_sigma=sigma_mc,
            expected_upper95=upper, zero_selected=n == 0,
        )
        curve = []
        for t in THRESHOLDS:
            curve.append(dict(threshold=float(t), selected=sum(1 for s, _ in best.values() if s >= t)))
        score_curves[name] = curve
    result['score_curves'] = score_curves
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2) + '\n')
    # Score-curve figure: selection versus the BDT working point.
    fig, ax = plt.subplots(figsize=(7.2, 4.4), constrained_layout=True)
    colors = dict(zip(MODES, plt.cm.tab10.colors))
    for name, info in MODES.items():
        curve = score_curves[name]
        x = [c['threshold'] for c in curve]
        y = [c['selected'] for c in curve]
        ax.plot(x, y, marker='o', ms=3.5, lw=1.4, color=colors[name], label=info['label'])
    ax.axvline(a.threshold, color='0.25', ls='--', lw=1, label='frozen tight score')
    ax.set_xlabel('BDT score threshold')
    ax.set_ylabel('selected events / 1000 generated')
    ax.set_xlim(0.45, 1.0)
    ax.set_xticks([0.5, 0.7, 0.9, 0.95, 0.99])
    ax.tick_params(axis='x', labelsize=8)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    fig.savefig(a.figure, dpi=160)
    plt.close(fig)
    print(json.dumps({k: {kk: v[kk] for kk in ('tight_total','expected_yield','expected_upper95','zero_selected')} for k, v in result['modes'].items()}, indent=2))


if __name__ == '__main__':
    main()
