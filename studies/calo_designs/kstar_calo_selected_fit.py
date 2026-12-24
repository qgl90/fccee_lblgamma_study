#!/usr/bin/env python3
"""Fit held-out weighted Kπγ spectra after the detector-specific BDT optimization."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import gaussian_kde

from kstar_calo_unbinned import continuous_asimov
from kstar_mass_fit import REPO


def fit(design, directory, selection, fd_over_fs):
    # One weight per simulated event within each independently normalized source.
    with np.load(directory/f'{design}_bd_test.npz') as d, np.load(directory/f'{design}_bs_test.npz') as s, \
         np.load(directory/f'{design}_zbb_test.npz') as b:
        mass_d, mass_s, mass_b = (a['mass_gev'] for a in (d,s,b))
        is_phi = b['phi_like']
        pieces = (mass_d, mass_s, mass_b[~is_phi], mass_b[is_phi])
        lengths = np.array([len(m) for m in pieces])
        if np.any(lengths < 2) or any(np.ptp(m) == 0. for m in pieces):
            raise ValueError(f'{design}: insufficient held-out shape information (Bd, Bs, other, phi: {lengths.tolist()}); '
                             'do not interpret absent MC as absent background')
        scales = np.array([d['event_weight'], s['event_weight'], b['event_weight'], b['event_weight']])
        yields = lengths*scales
        kde_d, kde_s, kde_b, kde_phi = [gaussian_kde(a) for a in pieces]
        # Coarser smooth modes for the held-out subsets; retain the exact narrow signal-like Bd direction.
        sensitivity = continuous_asimov((kde_d,kde_s), lambda u: kde_b(5.3+.3*u), kde_phi,
                                        yields, lengths[:2], knot_step=.25)
    test = selection['test']
    eff_d, eff_s = test['bd_selected_over_input'], test['bs_selected_over_input']
    ratio = yields[1]/yields[0] * fd_over_fs * eff_d/eff_s
    return {'cut': selection['cut'], 'smooth_morph_knot_spacing_mev': 75,
            'selected_efficiency_bd_bs': [eff_d, eff_s],
            'selected_mc_counts_bd_bs_other_phi': lengths.tolist(), 'expected_yields_bd_bs_other_phi': yields.tolist(),
            'conditional_bf_ratio_input': float(ratio), **sensitivity}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--selected', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    a = json.loads((args.selected/'fit_inputs.json').read_text())
    ref = json.loads((REPO/'config/radiative_flavour_reference.json').read_text())['published_fcc_benchmark']
    rows = {}
    unavailable = {}
    for name, design in a['designs'].items():
        try:
            rows[name] = fit(name, args.selected, design, ref['f_d']/ref['f_s'])
        except ValueError as exc:
            unavailable[name] = str(exc)
    out = {'scope': 'Post-optimization Asimov fit to weighted, held-out continuous mass densities. '
                    'Signal shape statistical calibration included; rates of Zbb components float but their '
                    'nominal morph bases are not a model-mismatching systematic. Relative yield-ratio precision equals '
                    'the relative BF-ratio precision only at fixed efficiencies and production fractions. '
                    'The nominal BF input is a charged fiducial-rate proxy, not a narrow-resonance determination.',
           'designs': rows, 'not_fittable': unavailable}
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    if not rows:
        raise SystemExit('No selected design has all four fit templates; see output for counts')


if __name__ == '__main__':
    main()
