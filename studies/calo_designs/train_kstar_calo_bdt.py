#!/usr/bin/env python3
"""Train one mass-blind BDT per v3 ECAL scenario; optimize a held-out Bs FoM."""
import argparse
import hashlib
import json
from pathlib import Path

import awkward as ak
import numpy as np
from scipy.stats import beta, chi2
import uproot
import xgboost as xgb

from kstar_calo_templates import winners
from kstar_calo_teraz import BASELINE, DETECTORS
from kstar_mass_fit import BD_MASS, BS_MASS, KSTAR_MASS, REPO


BASE_FEATURES = ('bk_mva_flight_xyz_sig', 'bk_mva_vertex_chi2', 'bk_mva_track1_d0sig',
                 'bk_mva_track2_d0sig', 'bk_mva_iso_c_charged_e', 'bk_mva_iso_c_charged_n')
FIT_RANGE = (5., 5.6)
BS_HALF_WIDTH = (BS_MASS-BD_MASS)/2
THRESHOLDS = np.r_[0., np.linspace(.05,.95,19), (.97, .98, .99, .995, .997, .999, .9995)]


def load(files, designs, sample, kpi_half_window):
    if len(files) < 3:
        raise ValueError(f'{sample}: need ≥3 disjoint files to train, validate and test')
    files = sorted(files, key=lambda p: hashlib.sha256(f'{sample}/{p.parent.parent.name}/{p.name}'.encode()).digest())
    splits = np.zeros(len(files), dtype=int)
    splits[::5] = 1
    splits[1::5] = 2
    manifest = []
    arrays = {d: [] for d in designs}
    for file, split in zip(files, splits, strict=True):
        keys = set(BASE_FEATURES) | {'bk_kst_mass', 'bk_truth_matched', 'input_entry'}
        cols = {d: ('bk_mass', 'bk_photon_energy') if d == 'nominal' else (f'bk_mass_calo_{d}', f'bk_gamma_e_calo_{d}')
                for d in designs}
        keys.update(c for pair in cols.values() for c in pair)
        if sample == 'zbb':
            keys.update(('bk_pion_index', 'bk_kaon_index', 'bk_photon_index', 'reco_mc_pdg',
                         'reco_mc_parent_pdg', 'reco_mc_parent_index'))
        with uproot.open(file) as f:
            if 'bdt_events_out' in f:
                raise ValueError('training on storage-BDT prefiltered files would bias the acceptance')
            t = f['events']; a = t.arrays(sorted(keys))
            manifest.append({'file': str(file), 'uuid': str(f.file.uuid), 'split': int(split),
                             'input_events': int(f['eventsProcessed'].member('fVal'))})
        if sample == 'zbb':
            p, k, g = a.bk_pion_index, a.bk_kaon_index, a.bk_photon_index
            pdg, pp, pi = a.reco_mc_pdg, a.reco_mc_parent_pdg, a.reco_mc_parent_index
            phi = ((abs(pdg[k]) == 321) & (pdg[k] == -pdg[p]) & (pp[k] == 333) & (pi[k] == pi[p]) &
                   (pdg[g] == 22) & (abs(pp[g]) == 531))
        for d, (mass_col, gam_col) in cols.items():
            m = a[mass_col]
            win = winners(m, a.bk_kst_mass, *FIT_RANGE, kpi_half_window=kpi_half_window)
            mask = a.bk_truth_matched[win] != 1 if sample == 'zbb' else a.bk_truth_matched[win] == 1
            cols_ = (mass_col, *BASE_FEATURES, gam_col)
            values = [ak.to_numpy(ak.flatten(a[c][win][mask])) for c in cols_]
            values.append(ak.to_numpy(ak.flatten(phi[win][mask])) if sample == 'zbb' else np.zeros(len(values[0])))
            arrays[d].append((int(split), np.column_stack(values).astype(np.float32)))
    return arrays, manifest


def projected_zbb(raw, scale):
    return {'raw': raw, 'expected': raw*scale,
            'poisson_95pct_upper': float(.5*chi2.ppf(.95, 2*(raw+1))*scale)}


def bdt_rejection(after, before, scale):
    upper_pass = (1. if after == before else beta.ppf(.95, after+1, before-after)) if before else None
    return {**projected_zbb(after, scale), 'raw_before_bdt': before,
            'pass_fraction': after/before if before else None,
            'rejection_factor': before/after if after else None,
            'rejection_factor_95pct_lower': float(1/upper_pass) if upper_pass is not None else None}


def purity(signal, other_signal, background):
    if signal == 0:
        return 0.
    return signal/(signal+other_signal+background)


def fom_row(counts, denom, generated):
    s, bd, _ = np.asarray(generated)*np.asarray(counts)/denom
    zbb = projected_zbb(counts[2], generated[2]/denom[2])

    def fom(background):
        total = s+bd+background
        return float(s/np.sqrt(total)) if total else 0.

    return {'signal_bs': float(s), 'cross_feed_bd': float(bd), 'background_zbb_unmatched': zbb['expected'],
            'background_zbb_poisson_95pct_upper': zbb['poisson_95pct_upper'],
            'fom': fom(zbb['expected']), 'fom_with_zbb_95pct_upper': fom(zbb['poisson_95pct_upper']),
            'counts_bs_bd_zbb': counts}


def train(design, samples, manifests, generated, out):
    data = [[np.concatenate([a for s, a in v[design] if s == k]) for k in range(3)] for v in samples]
    denom = np.asarray([[sum(f['input_events'] for f in m if f['split'] == s) for m in manifests] for s in range(3)])
    sig = np.concatenate((data[0][0], data[1][0]))[:, 1:-1]
    bkg = data[2][0][:, 1:-1]
    if not len(sig) or not len(bkg):
        raise ValueError('no signal or background winners in training files')
    model = xgb.XGBClassifier(n_estimators=400, max_depth=4, learning_rate=.05, tree_method='hist',
                              n_jobs=4, random_state=84201)
    w = np.r_[np.full(len(sig), .5/len(sig)), np.full(len(bkg), .5/len(bkg))]* (len(sig)+len(bkg))
    model.fit(np.concatenate((sig,bkg)), np.r_[np.ones(len(sig)), np.zeros(len(bkg))], sample_weight=w)
    model.save_model(out/f'{design}.bdt.json')
    scores = {s: [(model.predict_proba(a[s][:,1:-1])[:,1] if len(a[s]) else np.empty(0)) for a in data] for s in (1,2)}

    def evaluate(s, cut):
        in_window = [(score>cut) & (abs(a[s][:,0]-BS_MASS)<BS_HALF_WIDTH) for score,a in zip(scores[s],data,strict=True)]
        return fom_row([int(np.sum(b)) for b in in_window], denom[s], generated)

    validation = [{**evaluate(1,cut), 'cut': float(cut)} for cut in THRESHOLDS]
    cut = max(validation, key=lambda r: r['fom_with_zbb_95pct_upper'])['cut']
    test = evaluate(2,cut)
    test['cut_objective'] = 'Validation Bs FoM including scaled Bd leakage and the one-sided 95% Poisson Zbb upper yield'
    zbb = data[2][2]
    keep_zbb = scores[2][2] > cut
    test['zbb_after_bdt'] = {}
    zbb_scale = generated[2]/denom[2, 2]
    # The unresolved component can include unlabelled peaking backgrounds, not just random combinations.
    for name, region in (('fit_window', np.ones(len(zbb), dtype=bool)),
                         ('bs_window', abs(zbb[:, 0]-BS_MASS)<BS_HALF_WIDTH)):
        components = {}
        for component, mask in (('all_unmatched', region), ('phi_like', region & (zbb[:, -1] != 0)),
                                ('other_unresolved', region & (zbb[:, -1] == 0))):
            components[component] = bdt_rejection(int(np.count_nonzero(mask & keep_zbb)),
                                                  int(np.count_nonzero(mask)), zbb_scale)
        test['zbb_after_bdt'][name] = components
    for key, a, score, g, n in zip(('bs','bd','zbb'),data,scores[2],generated,denom[2],strict=True):
        keep = score>cut
        np.savez_compressed(out/f'{design}_{key}_test.npz', mass_gev=a[2][keep,0],
                            mass_before_bdt_gev=a[2][:,0], score=score[keep], event_weight=g/n,
                            phi_like=a[2][keep,-1].astype(bool))
        test[f'{key}_selected_fit_window'] = float(np.sum(keep)*g/n)
        test[f'{key}_selected_over_input'] = float(np.sum(keep)/n)
    # For the inclusive signal sample, compare to the Lambda-b Zbb-only benchmark;
    # in the narrow window B0 is explicitly a background to Bs.
    combined = test['bs_selected_fit_window']+test['bd_selected_fit_window']
    test['conditional_purity'] = {}
    for name, signal, other_signal, region in (
        ('combined_fit_window', combined, 0., 'fit_window'),
        ('bs_in_bs_window', test['signal_bs'], test['cross_feed_bd'], 'bs_window'),
    ):
        bkg = test['zbb_after_bdt'][region]['all_unmatched']
        test['conditional_purity'][name] = {
            'central': purity(signal, other_signal, bkg['expected']),
            'with_zbb_95pct_upper': purity(signal, other_signal, bkg['poisson_95pct_upper']),
        }
    return {'cut': cut, 'denominators_bs_bd_zbb': denom.tolist(), 'validation_scan': validation, 'test': test}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for s in ('bs', 'bd', 'zbb'):
        ap.add_argument(f'--{s}', type=Path, action='append', required=True, help='unfiltered Stage-1 directory; repeat for recovery')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--designs', nargs='+')
    ap.add_argument('--kpi-width-mev', type=int, choices=(100, 200), default=200, help='full width around PDG K*(892) mass')
    args = ap.parse_args()
    names = ['nominal', *(v['name'] for v in json.loads((REPO/DETECTORS).read_text())['designs'])]
    ds = args.designs or names
    if set(ds)-set(names):
        ap.error('unknown calorimeter hypotheses')
    archive = json.loads((REPO/BASELINE).read_text())['scenarios'][0]['normalization']
    # Absolute sample rates before the ranked-winner selection; no selection-efficiency proxy reused.
    generated = [archive[k] for k in ('bs_generated_charged_proxy','bd_generated_charged','n_zbb')]
    files = [[p for root in getattr(args,s) for p in root.glob('chunk_*.root')] for s in ('bs','bd','zbb')]
    half = args.kpi_width_mev/2000
    samples, manifest = zip(*(load(f,ds,s,half) for f,s in zip(files,('bs','bd','zbb'),strict=True)), strict=True)
    if any(sum(f['input_events'] for f in m) < 100_000 for m in manifest[:2]):
        raise ValueError('need at least 100,000 processed forced events per species before training')
    uuids = [f['uuid'] for m in manifest for f in m]
    if len(set(uuids)) != len(uuids):
        raise ValueError('duplicate Stage-1 inputs')
    args.out.mkdir(parents=True, exist_ok=True)
    results = {d: train(d, samples, manifest, generated, args.out) for d in ds}
    payload = {'scope': 'Frozen candidate rank before BDT. Inputs must share the same unfiltered Stage-1 configuration. The Bs input uses the LHCb fiducial-ratio production proxy. Zbb unmatched includes real peaking cross-feed; only matched Bd candidates vetoed. Dedicated peaking and non-b backgrounds not yet covered. Use the event-weighted continuous test spectra to validate the chosen cut and fit both signal yields.',
               'features_base': BASE_FEATURES, 'feature_by_design': 'bk_photon_energy or bk_gamma_e_calo_<design>',
               'kpi_window_gev': [KSTAR_MASS-half,KSTAR_MASS+half], 'mass_window_gev': FIT_RANGE,
               'fom_bs_window_gev': [BS_MASS-BS_HALF_WIDTH,BS_MASS+BS_HALF_WIDTH],
               'input_rate_bs_bd_zbb': generated, 'manifests_bs_bd_zbb': manifest, 'designs': results}
    (args.out/'fit_inputs.json').write_text(json.dumps(payload, indent=2)+'\n')


if __name__ == '__main__':
    main()
