#!/usr/bin/env python3
"""B0/Bs -> gamma gamma production normalisation and neutral-meson time integration.

The three branching-fraction conventions are deliberately separate:

* ``production_time``: B_th, the CP-averaged rate at t=0 with DeltaGamma->0
  normalization (Dettori-Guadagnoli Eq. 3);
* ``tagged_coherent_time_integrated``: Eq. (149) of arXiv:2009.02723,
  B_tag=B_th/(1-y^2), for equal B/Bbar flavour-tagged coherent production;
* ``untagged_time_integrated``: Dettori-Guadagnoli Eq. (2),
  B_ave=B_th*(1+A_DeltaGamma*y)/(1-y^2).

The proper time is x=Gamma*t and y=DeltaGamma/(2*Gamma), with
DeltaGamma=Gamma_L-Gamma_H.  The CP-averaged untagged rate is proportional to

    exp(-x) [cosh(y*x) + A_DeltaGamma*sinh(y*x)].

The SCET values in config/gg_b0_bs_theory_20261211.json are tagged-coherent
time-integrated predictions.  They must not be multiplied by another full
1/(1-y^2) factor.  A detector acceptance epsilon(x) is applied explicitly.

Usage:
  python3 studies/calo_designs/gg_normalization.py \
      --config config/gg_b0_bs_theory_20261211.json \
      --out docs/data/gg_normalization_scenarios_20261211.json
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

CONVENTIONS = (
    "production_time",
    "tagged_coherent_time_integrated",
    "untagged_time_integrated",
)


def validate_y(y):
    y = float(y)
    if not math.isfinite(y) or abs(y) >= 1.0:
        raise ValueError(f"|y| must be finite and smaller than one, got {y}")
    return y


def validate_asymmetry(a):
    a = float(a)
    if not math.isfinite(a) or abs(a) > 1.0:
        raise ValueError(f"|A_DeltaGamma| must not exceed one, got {a}")
    return a


def mixing_y(gamma, delta_gamma):
    """Return y=DeltaGamma/(2 Gamma), with both widths in the same units."""
    if gamma <= 0:
        raise ValueError("Gamma must be positive")
    return validate_y(delta_gamma / (2.0 * gamma))


def mixing_factor(convention, y, a_delta_gamma=0.0):
    """Full-acceptance branching fraction divided by B_th."""
    y = validate_y(y)
    a = validate_asymmetry(a_delta_gamma)
    if convention == "production_time":
        return 1.0
    if convention == "tagged_coherent_time_integrated":
        return 1.0 / (1.0 - y * y)
    if convention == "untagged_time_integrated":
        return (1.0 + a * y) / (1.0 - y * y)
    raise ValueError(f"unknown convention {convention!r}; choose from {CONVENTIONS}")


def production_time_branching(value, source_convention, y_source,
                              a_delta_gamma=0.0):
    """Convert any named convention to the production-time B_th."""
    factor = mixing_factor(source_convention, y_source, a_delta_gamma)
    return float(value) / factor


def branching_from_production_time(b_th, target_convention, y_target,
                                   a_delta_gamma=0.0):
    """Convert B_th to any named full-acceptance convention."""
    return float(b_th) * mixing_factor(target_convention, y_target,
                                       a_delta_gamma)


def convert_branching(value, source_convention, target_convention, y_source,
                      y_target=None, a_delta_gamma=0.0):
    """Convert between conventions, allowing different source/target y values."""
    if y_target is None:
        y_target = y_source
    b_th = production_time_branching(value, source_convention, y_source,
                                    a_delta_gamma)
    return branching_from_production_time(b_th, target_convention, y_target,
                                          a_delta_gamma)


def decay_shape(x, y, a_delta_gamma=0.0):
    """CP-averaged untagged decay density in x=Gamma*t at fixed y."""
    x = np.asarray(x, dtype=float)
    y = validate_y(y)
    a = validate_asymmetry(a_delta_gamma)
    return np.exp(-x) * (np.cosh(y * x) + a * np.sinh(y * x))


def full_time_integral(y, a_delta_gamma=0.0, tagged_coherent=False):
    """Full-acceptance time integral normalized to the production-time B_th.

    For untagged x=Gamma*t>=0, the integral is (1+A_DeltaGamma*y)/(1-y^2).
    For flavour-tagged coherent B Bbar production (SCET Eq. (149)), the
    CP-averaged sinh term cancels between opposite tags and the full integral
    is 1/(1-y^2), independent of polarization.  The latter is a normalized
    rate, not an instruction to integrate only x>=0 with the same density.
    """
    convention = ("tagged_coherent_time_integrated" if tagged_coherent else
                  "untagged_time_integrated")
    return mixing_factor(convention, y, a_delta_gamma)


def _laguerre_rule(order):
    if order < 8 or order > 176:
        raise ValueError("Gauss-Laguerre order must be in [8, 176]; use an analytic integral for a harder case")
    nodes, weights = np.polynomial.laguerre.laggauss(int(order))
    if not np.all(np.isfinite(nodes)) or not np.all(np.isfinite(weights)):
        raise ValueError("Gauss-Laguerre rule is numerically singular")
    return nodes, weights


def acceptance_integral(y, a_delta_gamma=0.0, epsilon=1.0, order=128):
    """Integral epsilon(x)*decay_density(x) dx over untagged x>=0.

    ``epsilon`` is a non-negative constant or a callable of x=Gamma*t.  Smooth
    callables use Gauss-Laguerre quadrature.  Use the analytic step/exponential
    helpers below for discontinuous or exactly integrable acceptances.  The
    result is normalized to the production-time rate B_th.
    """
    y = validate_y(y)
    a = validate_asymmetry(a_delta_gamma)
    if np.isscalar(epsilon):
        if epsilon < 0 or not math.isfinite(float(epsilon)):
            raise ValueError("constant acceptance must be finite and non-negative")
        return float(epsilon) * full_time_integral(y, a)
    if not callable(epsilon):
        raise TypeError("epsilon must be a constant or a callable of x=Gamma*t")
    nodes, weights = _laguerre_rule(order)
    values = np.asarray(epsilon(nodes), dtype=float)
    if values.shape != nodes.shape or not np.all(np.isfinite(values)):
        raise ValueError("epsilon(x) must return one finite value per quadrature node")
    if np.any(values < 0):
        raise ValueError("acceptance must be non-negative")
    exponent = y * nodes
    if np.max(np.abs(exponent)) > 700:
        raise ValueError("decay shape overflows; use a dedicated analytic or scaled integral")
    shape_without_exp = np.cosh(exponent) + a * np.sinh(exponent)
    integral = float(np.dot(weights, values * shape_without_exp))
    if not math.isfinite(integral):
        raise ValueError("acceptance integral is not finite")
    return integral


def step_acceptance_integral(y, a_delta_gamma, x0):
    """Integral for epsilon(x)=0 below x0 and one above x0 (analytic)."""
    y = validate_y(y)
    a = validate_asymmetry(a_delta_gamma)
    x0 = float(x0)
    if x0 < 0 or not math.isfinite(x0):
        raise ValueError("x0 must be finite and non-negative")
    if x0 == 0:
        return full_time_integral(y, a)
    em = math.exp(-(1.0 - y) * x0) / (1.0 - y)
    ep = math.exp(-(1.0 + y) * x0) / (1.0 + y)
    return 0.5 * ((1.0 + a) * em + (1.0 - a) * ep)


def exponential_acceptance_integral(y, a_delta_gamma, slope):
    """Integral for epsilon(x)=exp(-slope*x), requiring slope+1>|y|."""
    y = validate_y(y)
    a = validate_asymmetry(a_delta_gamma)
    slope = float(slope)
    if slope < 0 or slope + 1.0 <= abs(y):
        raise ValueError("exponential acceptance must be non-negative and integrable")
    denominator = (1.0 + slope) ** 2 - y * y
    return (1.0 + slope + a * y) / denominator


def acceptance_efficiency(y, a_delta_gamma=0.0, epsilon=1.0, order=128):
    """Acceptance-weighted rate relative to the same model at full acceptance."""
    numerator = acceptance_integral(y, a_delta_gamma, epsilon, order)
    return numerator / full_time_integral(y, a_delta_gamma)


def efficiency_model_bias(y, a_true, a_assumed, epsilon, order=128):
    """Dettori-Guadagnoli Eq. (8)-style efficiency-correction bias.

    The yield is generated with ``a_true`` but corrected with the efficiency
    computed under ``a_assumed``.  The return value is B_exp/B_ave(A_true),
    and is one when the assumed and true asymmetries coincide.
    """
    true_eff = acceptance_efficiency(y, a_true, epsilon, order)
    assumed_eff = acceptance_efficiency(y, a_assumed, epsilon, order)
    if assumed_eff <= 0:
        raise ValueError("assumed-model efficiency must be positive")
    return true_eff / assumed_eff


def observed_branching(b_th, y, a_delta_gamma=0.0, epsilon=1.0, order=128):
    """Observed B_th*integral epsilon(x)*decay_density(x) dx."""
    return float(b_th) * acceptance_integral(y, a_delta_gamma, epsilon, order)


def propagate_y_uncertainty(gamma, sigma_gamma, delta_gamma,
                            sigma_delta_gamma, correlation=0.0):
    """First-order y uncertainty including Cov(Gamma, DeltaGamma)."""
    if gamma <= 0 or sigma_gamma < 0 or sigma_delta_gamma < 0:
        raise ValueError("widths and uncertainties must be positive")
    if abs(correlation) > 1:
        raise ValueError("correlation must lie in [-1,1]")
    y = mixing_y(gamma, delta_gamma)
    d_d = 1.0 / (2.0 * gamma)
    d_g = -y / gamma
    covariance = correlation * sigma_gamma * sigma_delta_gamma
    variance = (d_d * sigma_delta_gamma) ** 2
    variance += (d_g * sigma_gamma) ** 2
    variance += 2.0 * d_d * d_g * covariance
    return y, math.sqrt(max(0.0, variance))


def mixing_uncertainty(b_th, convention, y, sigma_y, a_delta_gamma=0.0):
    """First-order absolute branching-fraction uncertainty from y alone."""
    y = validate_y(y)
    a = validate_asymmetry(a_delta_gamma)
    if sigma_y < 0:
        raise ValueError("sigma_y must be non-negative")
    denominator = (1.0 - y * y) ** 2
    if convention == "production_time":
        derivative = 0.0
    elif convention == "tagged_coherent_time_integrated":
        derivative = 2.0 * y / denominator
    elif convention == "untagged_time_integrated":
        derivative = (a + 2.0 * y + a * y * y) / denominator
    else:
        raise ValueError(f"unknown convention {convention!r}")
    return abs(float(b_th) * derivative * sigma_y)


def weighted_asymmetry(f_parallel, a_parallel, f_perp, a_perp):
    """Polarization-weighted CP-averaged mass-eigenstate rate asymmetry."""
    if f_parallel < 0 or f_perp < 0 or not math.isclose(
            f_parallel + f_perp, 1.0, rel_tol=0.0, abs_tol=1.e-9):
        raise ValueError("polarization fractions must be non-negative and sum to one")
    return (f_parallel * validate_asymmetry(a_parallel) +
            f_perp * validate_asymmetry(a_perp))


def production_yield(n_z, b_zbb, fragmentation_fraction, branching_fraction,
                     two_b_hadrons=2):
    """Expected B or Bbar decays for one neutral-meson species."""
    values = (n_z, b_zbb, fragmentation_fraction, branching_fraction,
              two_b_hadrons)
    if any(v < 0 for v in values):
        raise ValueError("production inputs must be non-negative")
    return n_z * b_zbb * two_b_hadrons * fragmentation_fraction * branching_fraction


def _scaled_errors(scale, central, up, down):
    return {
        "value": central * scale,
        "error_up": up * scale,
        "error_down": down * scale,
    }


def build_scenarios(config):
    """Build named E1 normalization scenarios without modifying frozen inputs."""
    hflav = config["sources"]["hflav_2026"]
    y_s, sigma_y_s = propagate_y_uncertainty(
        hflav["Gamma_s_ps_inv"], hflav["Gamma_s_error_ps_inv"],
        hflav["DeltaGamma_s_ps_inv"],
        hflav["DeltaGamma_s_error_ps_inv"],
        hflav["correlation_Gamma_s_DeltaGamma_s"])
    y_d = hflav["DeltaGamma_d_over_Gamma_d"] / 2.0
    sigma_y_d = hflav["DeltaGamma_d_over_Gamma_d_error"] / 2.0
    current = {"B0": (y_d, sigma_y_d), "Bs": (y_s, sigma_y_s)}

    result = {
        "schema_version": 1,
        "name": config["name"],
        "status": config["status"],
        "input_file": "config/gg_b0_bs_theory_20261211.json",
        "current_mixing": {
            "B0": {"y": y_d, "sigma_y": sigma_y_d},
            "Bs": {"y": y_s, "sigma_y": sigma_y_s},
        },
        "branching_fractions": {},
        "production_scenarios": {},
        "frozen_closure": {},
    }

    for meson in ("B0", "Bs"):
        theory = config["sm_branching_fractions"][meson]
        tagged = theory["tagged_time_integrated"]
        central = tagged["value"]
        y_ref = theory["reference_y"]
        y_now, sigma_y = current[meson]
        pol = theory["polarization"]
        asymmetry = weighted_asymmetry(
            pol["f_parallel"], pol["A_DeltaGamma_parallel"],
            pol["f_perp"], pol["A_DeltaGamma_perp"])
        b_th = production_time_branching(
            central, "tagged_coherent_time_integrated", y_ref)
        error_scale_th = b_th / central
        tagged_now = branching_from_production_time(
            b_th, "tagged_coherent_time_integrated", y_now)
        untagged_now = branching_from_production_time(
            b_th, "untagged_time_integrated", y_now, asymmetry)
        result["branching_fractions"][meson] = {
            "polarization_weighted_A_DeltaGamma": asymmetry,
            "reference_y": y_ref,
            "tagged_reference": _scaled_errors(
                1.0, central, tagged["error_up"], tagged["error_down"]),
            "production_time": _scaled_errors(
                error_scale_th, central, tagged["error_up"],
                tagged["error_down"]),
            "tagged_current": _scaled_errors(
                tagged_now / central, central, tagged["error_up"],
                tagged["error_down"]),
            "untagged_current": _scaled_errors(
                untagged_now / central, central, tagged["error_up"],
                tagged["error_down"]),
            "tagged_current_mixing_error": mixing_uncertainty(
                b_th, "tagged_coherent_time_integrated", y_now, sigma_y),
            "untagged_current_mixing_error": mixing_uncertainty(
                b_th, "untagged_time_integrated", y_now, sigma_y, asymmetry),
            "ratios_to_tagged_reference": {
                "production_time": b_th / central,
                "tagged_current": tagged_now / central,
                "untagged_current": untagged_now / central,
            },
        }

    for scenario_name, production in config["production"]["scenarios"].items():
        n_z = config["production"]["N_Z"]["value"]
        two = config["production"]["two_b_hadrons_per_Zbb"]
        entry = dict(production)
        entry["N_B0"] = production_yield(
            n_z, production["B_Zbb"], production["f_d"], 1.0, two)
        entry["N_Bs"] = production_yield(
            n_z, production["B_Zbb"], production["f_s"], 1.0, two)
        entry["expected_decays"] = {}
        for meson, n_mesons in (("B0", entry["N_B0"]),
                                ("Bs", entry["N_Bs"])):
            bfs = result["branching_fractions"][meson]
            entry["expected_decays"][meson] = {
                key: n_mesons * bfs[key]["value"]
                for key in ("tagged_reference", "production_time",
                            "tagged_current", "untagged_current")
            }
        result["production_scenarios"][scenario_name] = entry

    frozen = result["production_scenarios"]["frozen_20261210"]
    result["frozen_closure"] = {
        "N_B0": frozen["N_B0"],
        "N_Bs": frozen["N_Bs"],
        "N_B0_expected": 7.2e11,
        "N_Bs_expected": 1.8e11,
        "B0_tagged_reference": result["branching_fractions"]["B0"][
            "tagged_reference"]["value"],
        "Bs_tagged_reference": result["branching_fractions"]["Bs"][
            "tagged_reference"]["value"],
        "B0_tagged_reference_expected": 1.352e-8,
        "Bs_tagged_reference_expected": 2.964e-7,
        "passes": (
            frozen["N_B0"] == 7.2e11 and frozen["N_Bs"] == 1.8e11 and
            result["branching_fractions"]["B0"]["tagged_reference"]["value"]
            == 1.352e-8 and
            result["branching_fractions"]["Bs"]["tagged_reference"]["value"]
            == 2.964e-7
        ),
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text())
    result = build_scenarios(config)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {out}")
    print(json.dumps(result["frozen_closure"], indent=2))
    for meson in ("B0", "Bs"):
        bfs = result["branching_fractions"][meson]
        print(meson, "A_DeltaGamma=", bfs["polarization_weighted_A_DeltaGamma"])
        print("  ratios to frozen tagged reference:",
              bfs["ratios_to_tagged_reference"])


if __name__ == "__main__":
    main()