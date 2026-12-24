#!/usr/bin/env python3
"""Reweight EvtGen PHSP Dalitz points to declared single-photon theory.

Sampling is uniform in dE_gamma*dE_l on the generated (massive) support.
The default target is massless on its intersection with that support;
--finite-mass uses the generated masses and the complete massive Dalitz region.
"""
import argparse
import csv
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from theory import HBAR_GEV_S, PAPER_INPUTS, dalitz_density_e, partial_branching
from theory_massive import dalitz_components, partial_br_components

GEN_MASS_B = 5.2792600  # evtgen/evt.pdl
GEN_MASS_L = {'e': 0.00051099893, 'mu': 0.10565837}


def bounds(eg, ml):
    m = GEN_MASS_B
    q2 = m * (m - 2. * eg)
    e = m - eg
    c = e * (1. + ml**2 / q2) / 2.
    half = eg * (1. - ml**2 / q2) / 2.
    return c - half, c + half


def run(source, out, channel, threshold, inputs, nll, power, higher_twist, *, finite_mass=False):
    lepton_mass = GEN_MASS_L[channel]
    upper = (GEN_MASS_B**2 - lepton_mass**2) / (2*GEN_MASS_B)
    target_upper = upper if finite_mass else min(upper, inputs.m_B/2)
    if not 0 < threshold < target_upper:
        raise ValueError('hard-photon threshold must be strictly inside target support')
    proposal_area = quad(lambda e: bounds(e, lepton_mass)[1]-bounds(e, lepton_mass)[0], 0., upper, epsabs=1e-11)[0]
    args = dict(inputs=inputs, radiative='nll' if nll else 'none', power_corrections=power, xi_ht=higher_twist)
    scale = inputs.tau_B / HBAR_GEV_S
    # The Dalitz density at fixed E_gamma is quadratic in E_l: two-point
    # Gauss-Legendre integrates it exactly over the intersection.
    def integrate_lepton(eg):
        lo, hi = bounds(eg, lepton_mass)
        lo, hi = max(lo, inputs.m_B/2-eg), min(hi, inputs.m_B/2)
        if lo >= hi:
            return 0.
        c, dx = (hi+lo)/2., (hi-lo)/2.
        return scale * dx * sum(dalitz_density_e(eg, c+dx/np.sqrt(3)*s, **args) for s in (-1, 1))
    massive_summary = {}
    if finite_mass:
        args['inputs'] = replace(inputs, m_B=GEN_MASS_B)
        components = partial_br_components(threshold, lepton_mass, **args)
        expected = float(components.sum())
        massive_summary = dict(partial_br_by_component=dict(zip(('pointlike', 'structure_dependent', 'interference'),
                                                                 map(float, components))))
    else:
        expected = quad(integrate_lepton, threshold, target_upper, epsabs=1e-13)[0]
    with source.open(newline='') as stream:
        lepton_pdg = {'e': 11, 'mu': 13}[channel]
        rows = [r for r in csv.DictReader(stream) if abs(int(r['lepton_pdg'])) == lepton_pdg]
    if len(rows) < 2:
        raise ValueError('expected at least two direct generated chains')
    eg = np.array([float(r['egamma_star']) for r in rows])
    el = np.array([float(r['elepton_star']) for r in rows])
    keep = eg > threshold
    weights = np.zeros_like(eg)
    if finite_mass:
        dens = dalitz_components(eg[keep], el[keep], lepton_mass, **args).sum(axis=0)
    else:
        dens = dalitz_density_e(eg[keep], el[keep], **args)
    weights[keep] = proposal_area * scale * dens
    if not np.all(np.isfinite(weights) & (weights >= 0.)):
        raise ValueError('invalid model weights')
    event_rows = {}
    with (out / 'weights.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('input_file', 'event_entry', 'chain_slot', 'partial_br_importance_weight'))
        for r, weight in zip(rows, weights):
            identity = (r['input_file'], r['event_entry'])
            event_rows.setdefault(identity, []).append(float(weight))
            writer.writerow((*identity, r['chain_slot'], weight))
    # Several forced chains in one event are not independent MC draws.
    estimate = float(weights.mean())
    centered = [sum(ws)-len(ws)*estimate for ws in event_rows.values()]
    n = len(event_rows)
    if n < 2:
        raise ValueError('need at least two distinct input events to estimate MC error')
    se = float(np.linalg.norm(centered)*np.sqrt(n/(n-1))/len(weights))
    model = ('finite-mass single-real-photon spectrum, including pointlike and interference terms; no virtual or multiphoton corrections'
             if finite_mass else 'massless model on generated common support')
    report = dict(source=str(source), channel=channel, threshold_gev=threshold, proposal_mass_lepton_gev=lepton_mass,
                  model=model, parent_mass_gev=args['inputs'].m_B,
                  lambda_B_1gev=inputs.lambda_B, Vub=inputs.V_ub, **{k:v for k,v in args.items() if k!='inputs'},
                  generated_chains=len(weights), generated_events=n, chains_above_threshold=int(keep.sum()),
                  partial_br_model_mc=estimate, partial_br_model_mc_error=se, partial_br_common_support=expected,
                  partial_br_full_massless_support=partial_branching(e_min=threshold, **args), **massive_summary)
    (out / 'summary.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('kinematics', type=Path)
    p.add_argument('--channel', choices=tuple(GEN_MASS_L), required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--threshold', type=float, default=1.)
    p.add_argument('--lambda-b', type=float, default=PAPER_INPUTS.lambda_B)
    p.add_argument('--vub', type=float, default=PAPER_INPUTS.V_ub)
    p.add_argument('--nll', action='store_true')
    p.add_argument('--power', action='store_true')
    p.add_argument('--higher-twist', action='store_true', help='include the analytic hard-collinear term, not soft corrections')
    p.add_argument('--finite-mass', action='store_true', help='include massive Dalitz, pointlike and interference contributions')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    print(json.dumps(run(a.kinematics, a.out, a.channel, a.threshold,
                         replace(PAPER_INPUTS, lambda_B=a.lambda_b, V_ub=a.vub),
                         a.nll, a.power, a.higher_twist, finite_mass=a.finite_mass), indent=2))


if __name__ == '__main__':
    main()
