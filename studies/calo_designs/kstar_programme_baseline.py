#!/usr/bin/env python3
"""Reproduce FCC benchmark normalization and evaluate frozen Kπγ window overlap.

The two-bin model conditions on truth-matched candidates, including swapped K/π
assignments. It does not estimate reconstruction efficiency or additional backgrounds.
"""
import argparse
import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
REFERENCE = Path("config/radiative_flavour_reference.json")
SHAPES = Path("presentations/calo_designs_v3_20261206/signal_designs_summary.json")
DESIGNS = ("nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best")


def two_windows(matrix, bd_over_bs, target):
    """Poisson covariance per unit pre-window Bs count, with known response.

    Rows are disjoint Bd and Bs windows, columns are true Bd and Bs. Missing
    probability is outside the windows. The tail nuisance varies Bd→Bs at
    the expense of the outside category, holding the Bd-window fraction fixed.
    """
    response = np.asarray(matrix, dtype=float)
    if response.shape != (2, 2) or not np.isfinite(response).all() or np.any(response < 0):
        raise ValueError("expected a finite nonnegative 2x2 response")
    if np.any(response.sum(axis=0) > 1) or min(bd_over_bs, target) <= 0:
        raise ValueError("the two windows must be disjoint and the yield ratio/target positive")
    if np.any(response.diagonal() == 0):
        raise ValueError("both species must populate their own window")
    u = np.array([bd_over_bs, 1.0])
    mu = response @ u
    inv = np.linalg.inv(response)
    cov = (inv * mu) @ inv.T
    g = np.array([-1.0 / bd_over_bs, 1.0])  # grad(log(Bs/Bd)) per unit Bs count
    jac = -inv[:, 1] * bd_over_bs
    derivative = float(g @ jac)
    return {
        "yield_covariance_bd_bs_per_presel_bs_candidate": cov.tolist(),
        "relative_ratio_stat_times_sqrt_presel_bs_count": float(np.sqrt(g @ cov @ g)),
        "bd_over_bs_in_bs_window": float(response[1, 0] * bd_over_bs / response[1, 1]),
        "d_log_ratio_d_bd_leakage": derivative,
        "absolute_bd_leakage_error_for_target": target / abs(derivative),
    }


def calculate(reference, shape, target):
    fcc = reference["published_fcc_benchmark"]
    one = np.prod([fcc[k] for k in ("n_z", "z_hadronic_bf", "r_b", "f_d", "bd_kstar_gamma_bf")])
    fcc_ratio = fcc["bd_to_bs_event_ratio"]
    # One projected Bs count per 92 Bd, before subsidiary branching or selection.
    n_d = 2 * float(one)
    n_s = n_d / fcc_ratio
    counting = float(np.sqrt(1 / n_s + 1 / n_d))
    # LHCb measures a fiducial final-state ratio, not an inclusive Bs->K* BF.
    low = reference["rate_ratios"]["bs_to_bd_kpi_low"]["value"]
    # Historical ratio as a scale only: vary s→d at fixed Xs and d efficiency.
    inclusive_ratio = reference["rate_ratios"]["xd_to_xs_babar"]["value"]
    ratio = fcc["f_d"] / (fcc["f_s"] * low)
    out = {
        "scope": "Published academic normalization and truth-matched candidate overlap diagnostic, not FCC-ee sensitivity. Equal Bd and Bs pre-window efficiencies for the ratio scan; no non-signal background, finite-MC errors, detector/PID systematics, or fragmentation error included.",
        "sources": [str(REFERENCE), str(SHAPES)],
        "windows": "Both centered at nominal masses with half-width (m_Bs-m_Bd)/2; rows Bd then Bs; columns true Bd then Bs.",
        "published_benchmark": {
            "bd_written_formula": float(one), "bd_counting_two_b_hadrons": n_d,
            "bs_at_published_ratio": n_s, "bd_over_bs": fcc_ratio,
            "perfect_separation_poisson_relative_bf_ratio": counting,
            "perfect_separation_poisson_relative_ckm_ratio_fixed_theory": 0.5 * counting,
        },
        "low_kpi_proxy": {
            "bd_over_bs_equal_efficiency": ratio,
            "condition": "Uses the low-m(Kpi) LHCb ratio with benchmark f_d/f_s; template selection is not identical to the LHCb fiducial region. Proxy only; not a rate prediction for this selection.",
        },
        "target_relative_ratio_component": target,
        "inclusive_leakage_scale_not_detector_estimate": {
            "reference_xd_over_xs": inclusive_ratio,
            "absolute_s_to_d_error_per_unit_d_efficiency_for_target": target * inclusive_ratio,
            "condition": "Leading derivative at fixed true Xs count: sigma(P_s→d) <= target * R_d/s * P_d→d. The BaBar ratio sets scale only; exposure, selection, and rest-frame threshold are not assumed.",
        },
        "designs": {},
    }
    for name in DESIGNS:
        p = shape["separation_kstgamma"][name]
        matrix = [[p["b0_in_b0_window"], p["bs_in_b0_window"]],
                  [p["b0_in_bs_window"], p["bs_in_bs_window"]]]
        out["designs"][name] = {
            "peak_separation_iqr_sigma": p["nsigma"], "matrix": matrix,
            "published_ratio": two_windows(matrix, fcc_ratio, target),
            "low_kpi_proxy": two_windows(matrix, ratio, target),
        }
    return out


def plot(result, path):
    import matplotlib.pyplot as plt

    labels = ["Nominal IDEA", "IDEA towers (emulated)", "IDEA crystal", "CLD", "ALLEGRO",
              "ALFA response proxy", "Idealised best"]
    designs = result["designs"]
    values = [designs[name]["low_kpi_proxy"] for name in DESIGNS]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True, layout="constrained")
    for ax, field, title, factor in (
        (axes[0], "bd_over_bs_in_bs_window", "Bd candidates per Bs candidate\nin the Bs window", 1),
        (axes[1], "absolute_bd_leakage_error_for_target",
         f"Allowed Bd leakage error [percentage points]\nfor a {result['target_relative_ratio_component']:.1%} ratio contribution", 100),
    ):
        ax.barh(labels, [v[field] * factor for v in values], color="#32628d")
        ax.set_title(title, fontsize=11)
        ax.grid(axis="x", alpha=0.3)
        ax.set_axisbelow(True)
    axes[0].invert_yaxis()
    fig.suptitle("FCC-ee Kπγ: frozen candidate overlap, equal-efficiency rate proxy")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure", type=Path)
    parser.add_argument("--target", type=float, default=0.01,
                        help="Example allocated fractional Bs/Bd ratio error from the Bd tail")
    args = parser.parse_args()
    reference, shape = (json.loads((REPO / p).read_text()) for p in (REFERENCE, SHAPES))
    result = calculate(reference, shape, args.target)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    if args.figure is not None:
        plot(result, args.figure)


if __name__ == "__main__":
    main()
