#!/usr/bin/env python3
"""Global LCDA sensitivity fit for the radiative B programme.

This is a Gaussian/Asimov sensitivity model, not a fit to FCC-ee data.  The
leading-power scaling B ~ f_B^2 / lambda_B^2 is used to map the charged and
neutral rate measurements onto lambda_Bu, lambda_Bd and lambda_Bs.  External
lattice, CKM and isospin inputs are priors; the FCC-ee neutral and charged
likelihoods are taken from the frozen projections.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Ellipse

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PARAMS = ('ln_lambda_Bu', 'ln_lambda_Bd', 'ln_lambda_Bs', 'ln_f_B', 'ln_f_Bs', 'ln_Vub')
LAMBDA0 = 0.35
F_B0 = 0.1900
F_BS0 = 0.2303
VUB0 = 0.0037
DESIGNS = ('nominal', 'idea_delphes', 'idea_crystal', 'cld', 'allegro', 'grainita', 'best')


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def load_inputs(args):
    neutral = json.loads(Path(args.neutral).read_text())
    charged = json.loads(Path(args.charged).read_text())
    reference = json.loads(Path(args.reference).read_text())
    signal = json.loads(Path(args.signal).read_text())
    return neutral, charged, reference, signal


def neutral_covariance(point, theory_floor):
    s0 = point['B0_rel_precision']
    ss = point['Bs_rel_precision']
    sr = point['sigma_log_ratio_stat']
    rho = (s0 * s0 + ss * ss - sr * sr) / (2.0 * s0 * ss)
    rho = float(np.clip(rho, -0.999, 0.999))
    cov = np.array([[s0 * s0, rho * s0 * ss], [rho * s0 * ss, ss * ss]])
    # A common anti-correlated shift adds exactly theory_floor^2 to ln(Bs/B0).
    cov += 0.25 * theory_floor * theory_floor * np.array([[1.0, -1.0], [-1.0, 1.0]])
    return cov


def add_row(rows, values, sigma, covariance=None):
    rows.append((np.asarray(values, dtype=float), np.asarray(covariance if covariance is not None else np.diag(np.asarray(sigma, dtype=float) ** 2), dtype=float)))


def build(scenario, design, neutral, charged, reference, signal, *, lattice='current',
          sigma_isospin=0.10, sigma_su3=0.20, theory_floor=0.05, vub_sigma=0.05):
    """Return A, y and covariance for a named scenario."""
    entries = []
    def add(values, cov, central):
        entries.append((np.atleast_2d(np.asarray(values, dtype=float)),
                        np.atleast_2d(np.asarray(cov, dtype=float)),
                        np.atleast_1d(np.asarray(central, dtype=float))))
    # Current external B0 measurement: 3.7e-8 +- 2.4e-8 (Belle/Belle II).
    b0_meas = 3.7e-8
    b0_err = 2.4e-8
    b0_ref = reference['modes']['B0_gammagamma']['sm']['value']
    add([0.0, -2.0, 0.0, 2.0, 0.0, 0.0],
        [[np.log(b0_err / b0_meas) ** 2]], [np.log(b0_meas / b0_ref)])
    if scenario in ('B', 'D'):
        p = neutral['points'][design]
        cov = neutral_covariance(p, theory_floor)
        add([[0.0, -2.0, 0.0, 2.0, 0.0, 0.0],
             [0.0, 0.0, -2.0, 0.0, 2.0, 0.0]], cov, [0.0, 0.0])
    if scenario in ('C', 'D'):
        sig = np.asarray(charged['with_exclusive']['fixed_mc']['sigma_mu'], dtype=float)
        # Two charged measurements, both scale as Vub^2 f_B^2 / lambda_Bu^2.
        add([[-2.0, 0.0, 0.0, 2.0, 0.0, 2.0],
             [-2.0, 0.0, 0.0, 2.0, 0.0, 2.0]], np.diag(sig * sig), [0.0, 0.0])
    # External lattice and CKM priors.
    lattice_sigma = {'current': (1.3 / 190.0, 1.3 / 230.3),
                     'future': (0.003, 0.002)}[lattice]
    for index, sigma in ((3, lattice_sigma[0]), (4, lattice_sigma[1])):
        vector = np.zeros(6); vector[index] = 1.0
        add(vector, [[sigma * sigma]], [0.0])
    vector = np.zeros(6); vector[5] = 1.0
    add(vector, [[vub_sigma * vub_sigma]], [0.0])
    # Isospin and SU(3) breaking priors.
    vector = np.zeros(6); vector[0] = 1.0; vector[1] = -1.0
    add(vector, [[sigma_isospin * sigma_isospin]], [0.0])
    vector = np.zeros(6); vector[2] = 1.0; vector[1] = -1.0
    add(vector, [[sigma_su3 * sigma_su3]], [0.0])
    A = np.vstack([entry[0] for entry in entries])
    y = np.concatenate([entry[2] for entry in entries])
    n = len(y)
    C = np.zeros((n, n))
    offset = 0
    for _, cov, central in entries:
        size = len(central)
        C[offset:offset+size, offset:offset+size] = cov
        offset += size
    return A, y, C

def solve(A, y, C):
    weight = np.linalg.inv(C)
    fisher = A.T @ weight @ A
    cov = np.linalg.inv(fisher)
    params = cov @ A.T @ weight @ y
    residual = y - A @ params
    chi2 = float(residual @ weight @ residual)
    return params, cov, chi2


def summarize(params, cov):
    params = np.asarray(params, dtype=float)
    lam = LAMBDA0 * np.exp(params[:3])
    sigma_ln = np.sqrt(np.diag(cov)[:3])
    std = np.sqrt(np.diag(cov))
    corr = cov / np.outer(std, std)
    r = float(np.exp(params[1] - params[2]))
    sigma_r = float(np.sqrt(cov[1, 1] + cov[2, 2] - 2.0 * cov[1, 2]))
    rs = float(np.exp(params[2] - params[1]))
    return {
        'lambda_Bu_gev': float(lam[0]), 'lambda_Bd_gev': float(lam[1]), 'lambda_Bs_gev': float(lam[2]),
        'lambda_Bu_rel': float(sigma_ln[0]), 'lambda_Bd_rel': float(sigma_ln[1]),
        'lambda_Bs_rel': float(sigma_ln[2]),
        'lambda_Bd_over_Bs': r, 'lambda_Bd_over_Bs_rel': sigma_r,
        'lambda_Bs_over_Bd': rs, 'lambda_Bs_over_Bd_rel': sigma_r,
        'f_B_gev': float(F_B0 * np.exp(params[3])), 'f_B_rel': float(std[3]),
        'f_Bs_gev': float(F_BS0 * np.exp(params[4])), 'f_Bs_rel': float(std[4]),
        'Vub': float(VUB0 * np.exp(params[5])), 'Vub_rel': float(std[5]),
        'correlations': {name: corr[i].tolist() for i, name in enumerate(PARAMS)},
        'parameter_covariance': cov.tolist(),
        'parameter_central': params.tolist(),
    }


def run(reference, signal, neutral, charged, args):
    scenarios = {}
    for scenario in ('A', 'B', 'C', 'D'):
        scenarios[scenario] = {}
        designs = DESIGNS if scenario in ('B', 'D') else ('nominal',)
        for design in designs:
            A, y, C = build(scenario, design, neutral, charged, reference, signal,
                            sigma_isospin=args.sigma_isospin, sigma_su3=args.sigma_su3,
                            theory_floor=args.theory_floor, vub_sigma=args.vub_sigma)
            params, cov, chi2 = solve(A, y, C)
            scenarios[scenario][design] = summarize(params, cov) | {'chi2': chi2, 'n_observations': int(len(y))}
    future = {}
    for design in ('nominal', 'idea_crystal', 'best'):
        A, y, C = build('D', design, neutral, charged, reference, signal, lattice='future',
                        sigma_isospin=args.sigma_isospin, sigma_su3=args.sigma_su3,
                        theory_floor=args.theory_floor, vub_sigma=args.vub_sigma)
        params, cov, chi2 = solve(A, y, C)
        future[design] = summarize(params, cov) | {'chi2': chi2, 'n_observations': int(len(y))}
    return scenarios, future


def ellipse(axis, central, cov, color, label):
    # 68% and 95% two-parameter contours.
    values, vectors = np.linalg.eigh(cov)
    order = values.argsort()[::-1]
    values = values[order]
    vectors = vectors[:, order]
    angle = np.degrees(np.arctan2(vectors[1, 0], vectors[0, 0]))
    for nsigma, alpha in ((1.515, 0.20), (2.447, 0.10)):
        axis.add_patch(Ellipse(central, 2 * nsigma * np.sqrt(values[0]),
                               2 * nsigma * np.sqrt(values[1]), angle=angle,
                               facecolor=color, edgecolor=color, alpha=alpha, lw=1.2))
    axis.plot([], [], color=color, label=label)


def figure(report, path):
    scenarios = report['scenarios']
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.9))
    colors = {'A': '#888888', 'B': '#4c78a8', 'C': '#f58518', 'D': '#54a24b'}
    for scenario in ('A', 'B', 'C', 'D'):
        point = scenarios[scenario]['best' if scenario in ('B', 'D') else 'nominal']
        params = np.asarray(point['parameter_central'])
        cov = np.asarray(point['parameter_covariance'])
        # Axes: lambda_Bu and lambda_Bd/lambda_Bs, both log-ratio coordinates.
        central = (params[0], params[1] - params[2])
        sub = cov[np.ix_([0, 1, 2], [0, 1, 2])]
        jac = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, -1.0]])
        draw_cov = jac @ sub @ jac.T
        ellipse(axes[0], central, draw_cov, colors[scenario], scenario)
    axes[0].set_xlabel(r'$\ln(\lambda_{Bu}/\lambda_0)$')
    axes[0].set_ylabel(r'$\ln(\lambda_{Bd}/\lambda_{Bs})$')
    axes[0].set_title('Global fit: A external, B + diphoton, C + charged, D all', loc='left', fontsize=11)
    axes[0].axhline(0.0, color='#999999', lw=0.7, ls=':')
    axes[0].axvline(0.0, color='#999999', lw=0.7, ls=':')
    axes[0].legend(frameon=False, fontsize=8, loc='best')
    # Parameter precision comparison at the best design.
    labels = ['A', 'B', 'C', 'D']
    x = np.arange(len(labels))
    width = 0.36
    bu = [100 * scenarios[s]['best' if s in ('B', 'D') else 'nominal']['lambda_Bu_rel'] for s in labels]
    rs = [100 * scenarios[s]['best' if s in ('B', 'D') else 'nominal']['lambda_Bd_over_Bs_rel'] for s in labels]
    axes[1].bar(x - width / 2, bu, width, label=r'$\lambda_{Bu}$', color='#4c78a8')
    axes[1].bar(x + width / 2, rs, width, label=r'$\lambda_{Bd}/\lambda_{Bs}$', color='#f58518')
    axes[1].set_xticks(x); axes[1].set_xticklabels(labels)
    axes[1].set_ylabel('relative uncertainty [%]')
    axes[1].set_title('Scenario precision at the best design', loc='left', fontsize=11)
    axes[1].legend(frameon=False)
    axes[1].set_yscale('log')
    for index, value in enumerate(bu):
        axes[1].text(index - width / 2, value, f'{value:.2g}', ha='center', va='bottom', fontsize=8)
    for index, value in enumerate(rs):
        axes[1].text(index + width / 2, value, f'{value:.2g}', ha='center', va='bottom', fontsize=8)
    fig.suptitle('Global LCDA sensitivity: Gaussian/Asimov model, not an FCC-ee measurement', fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--neutral', type=Path, default=REPO / 'docs/data/gg_flavour_ratio_20261212.json')
    parser.add_argument('--charged', type=Path, default=REPO / 'docs/data/bplus_lnugamma_combined_fit_20261213.json')
    parser.add_argument('--reference', type=Path, default=REPO / 'config/radiative_bf_reference.json')
    parser.add_argument('--signal', type=Path, default=REPO / 'outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--figure', type=Path, required=True)
    parser.add_argument('--sigma-isospin', type=float, default=0.10)
    parser.add_argument('--sigma-su3', type=float, default=0.20)
    parser.add_argument('--theory-floor', type=float, default=0.05)
    parser.add_argument('--vub-sigma', type=float, default=0.05)
    args = parser.parse_args()
    neutral, charged, reference, signal = load_inputs(args)
    scenarios, future = run(reference, signal, neutral, charged, args)
    report = {
        'name': 'bplus_lnugamma_global_lcda_20261213',
        'status': 'projected_gaussian_sensitivity_not_a_measurement',
        'assumptions': {
            'lambda0_gev': LAMBDA0, 'f_B0_gev': F_B0, 'f_Bs0_gev': F_BS0, 'Vub0': VUB0,
            'lattice_f_B_sigma_rel': 1.3 / 190.0, 'lattice_f_Bs_sigma_rel': 1.3 / 230.3,
            'lattice_future_sigma_rel': [0.003, 0.002],
            'vub_sigma_rel': args.vub_sigma,
            'sigma_isospin': args.sigma_isospin, 'sigma_su3': args.sigma_su3,
            'theory_floor_on_log_R': args.theory_floor,
            'external_B0_measurement': [3.7e-8, 2.4e-8],
            'external_Bs_limit_90cl': 3.1e-6,
            'notes': 'Leading-power B ~ f_B^2/lambda_B^2 mapping; no logarithmic moments or differential shape constraints; Bs limit and current charged external data not included as central constraints; E is not evaluated.'
        },
        'inputs': {'neutral': str(args.neutral), 'charged': str(args.charged),
                   'reference': str(args.reference), 'signal': str(args.signal),
                   'neutral_sha256': sha(args.neutral), 'charged_sha256': sha(args.charged)},
        'scenarios': scenarios, 'future_lattice': future,
        'scenario_E': {
            'status': 'not_evaluated',
            'reason': 'Requires background-folded differential E* and angular templates; WP8 is signal-only and does not establish a differential constraint.'
        },
    }
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    figure(report, args.figure)
    print(json.dumps({s: {d: {'lambda_Bu_rel': v['lambda_Bu_rel'],
                               'lambda_Bd_over_Bs_rel': v['lambda_Bd_over_Bs_rel'],
                               'lambda_Bs_rel': v['lambda_Bs_rel']}
                          for d, v in scenarios[s].items()} for s in scenarios}, indent=2))


if __name__ == '__main__':
    main()
