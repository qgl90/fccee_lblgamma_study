#!/usr/bin/env python3
"""E3 pilot: analytic photon-response propagation and same-chunk residual checks for B -> gamma gamma.

Scope
-----
One Stage-1 chunk of at most 1,000 processed events (B0 -> gamma gamma, truth parent 511).  The Stage-1
tuple holds, per candidate row, the nominal Delphes mass ``gg_mass`` and one emulated mass
``gg_mass_calo_<design>`` per named design of the design table that produced it.  This module

  1. pairs nominal and emulated masses on the SAME truth-matched candidate rows and counts empty,
     invalid, row and unique-event populations separately;
  2. validates exact event identity against the matched Stage-0 EDM4hep file through ``input_entry``
     (``analysis/studies/input_entry.py``): unique in-range entries, bit-identical reconstructed photon
     4-vectors, bit-identical per-reco-particle ``reco_mc_index`` recomputed from
     ``MCRecoAssociations#0`` (reco) / ``#1`` (MC), and the libstdc++ hash of the stored
     ``input_file_hash``;
  3. when (and only when) identity is validated, reads the true photons and measures truth residuals,
     photon energy response in bins of true energy (linearity), nominal Delphes direction residuals and
     the mass response in bins of the pair energy; without validated identity only the plug-in prediction
     at reconstructed kinematics is produced and labelled as such;
  4. propagates the photon terms analytically to the mass (first order, independent fluctuations),
     compares predicted and observed widths for every design of the table that produced the file, and
     compares DSCB core and tails of nominal and emulated masses on the common rows, marking limited fits.

Propagation (m^2 = 2 E1 E2 (1 - cos psi), E_i -> E_i (1 + eps_i), n_i -> n_i + delta_i)
-------------------------------------------------------------------------------------
    sigma_m^2 = E1 E2 [ sin^2(psi/2) (r1^2 + r2^2) + cos^2(psi/2) (s1^2 + s2^2) ]

  r_i = sqrt(stochastic^2/E_i + constant^2 + electronics^2/E_i^2)     relative energy resolution
  s_i = per-tangent-component direction sigma [rad]; delta_i is isotropic in the tangent plane of n_i
        (``calo_emulation.h``: ``ang * (g1 u + g2 v)`` with two independent unit Gaussians), so
        var(delta_1 . n_2) = s_1^2 sin^2(psi).  sin^2(psi/2) = |n1 - n2|^2/4 and cos^2(psi/2) =
        |n1 + n2|^2/4 are evaluated from the unit vectors, so psi -> 0 (parallel photons: m = 0, the
        relative width diverges, the absolute width stays finite and the linearisation fails) and psi -> pi
        (back to back: energy terms only) are exact.  The validity of the linearisation is flagged by the
        heuristic ``nonlinearity = sqrt(s1^2 + s2^2)/(2 sin(psi/2))``, which approximates noise/psi only at
        small psi; ``linear_regime`` requires it and both energy resolutions below 0.3 (not an error bound).
        E <= 0 or non-finite inputs give NaN, never a silent zero.

Direction noise per design follows ``calo_emulation.h::smear_cluster`` literally:
  * ``angular_a`` present (>= 0): s = 1e-3 sqrt(a^2/E + b^2/E^2 + c^2), Gaussian, per tangent component;
  * else tower mode and ``angular`` < 0: the reconstructed direction is drawn uniformly in the same
    eta-phi tower as the truth direction (the Delphes ``SmearTowerCenter true`` behaviour of
    ``cards/card_IDEA.tcl``).  The tower (eta, phi) error is a difference of two uniforms for a truth
    position that is itself random inside the tower: variance pitch^2/6 per coordinate ("marginal", the
    convention of the ``calo_emulation.h`` header, 0.02/sqrt(6) = 8.2 mrad); a truth fixed at the tower
    centre would give pitch^2/12 ("centered").  The tower metric is ds^2 = sin^2(theta) (d eta^2 +
    d phi^2), so both tangent components carry sigma = sin(theta) pitch/sqrt(6) (isotropic);
  * else ``angular`` > 0: Gaussian with that sigma per tangent component; otherwise no direction noise.
The card's phi pitch is pi/157 = 0.0200102 (0.05 % above the emulator's 0.02); that is not modelled.

What is NOT established here
----------------------------
No shower shape, cluster seed, merging (the sample has one MC photon per cluster), threshold or
neighbouring-activity model is varied; the named designs are truth-level emulations of the same Delphes
production, not regenerated samples; stress scenarios are hypothetical analytic rescalings of the same
candidates; nothing here enters a likelihood.  Truth labels are used only to select the response sample.

Usage
-----
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_detector_response.py \\
      --out /tmp/rquaglia@cern.ch/gg_detector_response/b0_v3_chunk0.json
  # v1 file (no input_entry: plug-in only, labelled with the v1 design table):
  myenv/bin/python studies/calo_designs/gg_detector_response.py \\
      --stage1 outputs/studies/b2gammagamma_v5_calo_100k/stage1/bd2gammagamma/chunk_0.root
Without ``--out`` the strict JSON document is written to stdout; messages go to stderr.
"""

import argparse
import hashlib
import json
import math
import platform
import sys
import zlib
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.special import erf, expit, ndtri

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EOS_STUDIES = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies"
DEFAULT_STAGE1 = f"{EOS_STUDIES}/sig_v5_calo_v3_gg/stage1/bd2gammagamma/chunk_0.root"
DEFAULT_STAGE0 = (f"{EOS_STUDIES}/b2gammagamma_v5_calo_100k/stage0/bd2gammagamma/chunks/"
                  "bd2gammagamma_nev100000_chunk0_IDEA_edm4hep.root")
DESIGN_TABLES = ("config/calo_designs_v1.json", "config/calo_designs_v2.json",
                 "config/calo_designs_v3.json")

MAX_PROCESSED_EVENTS = 1000
FIT_RANGE = (4.6, 6.0)                       # frozen fit range, strict boundaries (gg_sm_reach.py)
DEFAULT_SEED = 20261211
DEFAULT_REPLICAS = 200
MIN_BIN_ROWS = 30                            # below this a bin is reported but marked limited
LINEAR_LIMIT = 0.3                           # heuristic: linearised propagation trusted below this noise/opening ratio
ONE_SIGMA = math.erf(1.0 / math.sqrt(2.0))   # 0.682689...: central Gaussian +-1 sigma coverage
HALF68_PERCENTILES = (50.0 * (1.0 - ONE_SIGMA), 50.0 * (1.0 + ONE_SIGMA))
IQR_TO_SIGMA = 1.3489795003921636
ECAL_FRONT_FACE_MM = (2250.0, 2500.0)        # barrel radius, endcap |z|: calo_emulation.h::impact
TOWER_VARIANCE_DIVISOR = {"marginal": 6.0, "centered": 12.0}
NOMINAL_DELPHES = {                          # cards/card_IDEA.tcl: ECalResolutionFormula, EtaPhiRes 0.02
    "name": "nominal",
    "stochastic": 0.03, "constant": 0.005, "electronics": 0.002,
    "angular": -1.0, "merge_mode": "tower", "merge_size": 0.02,
}
STRESS_SCENARIOS = (                         # hypothetical analytic rescalings, never regenerated
    ("energy_scale_m0p5pct", {"energy_scale": -0.005}),
    ("energy_scale_m0p1pct", {"energy_scale": -0.001}),
    ("energy_scale_p0p1pct", {"energy_scale": 0.001}),
    ("energy_scale_p0p5pct", {"energy_scale": 0.005}),
    ("stochastic_x1p5", {"stochastic_factor": 1.5}),
    ("stochastic_x2", {"stochastic_factor": 2.0}),
    ("constant_x2", {"constant_factor": 2.0}),
    ("angular_x1p5", {"angular_factor": 1.5}),
    ("angular_x2", {"angular_factor": 2.0}),
)
STAT_KEYS = ("median", "mean", "std", "half68", "sigma_iqr")

ROW_BRANCHES = (
    "gg_photon1_index", "gg_photon2_index", "gg_mass", "gg_truth_matched", "gg_mc_index",
    "gg_photon1_px", "gg_photon1_py", "gg_photon1_pz", "gg_photon1_energy",
    "gg_photon2_px", "gg_photon2_py", "gg_photon2_pz", "gg_photon2_energy",
)
STAGE0_BRANCHES = {
    "reco_energy": "ReconstructedParticles/ReconstructedParticles.energy",
    "reco_px": "ReconstructedParticles/ReconstructedParticles.momentum.x",
    "reco_py": "ReconstructedParticles/ReconstructedParticles.momentum.y",
    "reco_pz": "ReconstructedParticles/ReconstructedParticles.momentum.z",
    "mc_pdg": "Particle/Particle.PDG",
    "mc_status": "Particle/Particle.generatorStatus",
    "mc_px": "Particle/Particle.momentum.x",
    "mc_py": "Particle/Particle.momentum.y",
    "mc_pz": "Particle/Particle.momentum.z",
    "mc_mass": "Particle/Particle.mass",
    "mc_vx": "Particle/Particle.vertex.x",
    "mc_vy": "Particle/Particle.vertex.y",
    "mc_vz": "Particle/Particle.vertex.z",
    "mc_parents_begin": "Particle/Particle.parents_begin",
    "mc_parents_end": "Particle/Particle.parents_end",
    "mc_parent_index": "Particle#0/Particle#0.index",
    "assoc_reco": "MCRecoAssociations#0/MCRecoAssociations#0.index",
    "assoc_mc": "MCRecoAssociations#1/MCRecoAssociations#1.index",
    "photon_list": "Photon#0/Photon#0.index",
}


# --------------------------------------------------------------------------------------------------
# Photon response model and analytic propagation
# --------------------------------------------------------------------------------------------------

def energy_resolution(energy, stochastic, constant, electronics):
    """Relative ECAL resolution sqrt(s^2/E + c^2 + n^2/E^2), E in GeV; NaN for E <= 0 or non-finite."""
    e = np.asarray(energy, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.sqrt(stochastic ** 2 / e + constant ** 2 + electronics ** 2 / (e * e))
    return np.where(np.isfinite(e) & (e > 0.0), rel, np.nan)


def tower_direction_sigma(sin_theta, pitch, convention="marginal"):
    """Per-tangent-component sigma [rad] of eta-phi tower noise: sin(theta) * pitch / sqrt(divisor).

    ``marginal`` (pitch^2/6): truth uniform in the tower and an independent uniform reconstruction
    (``calo_emulation.h``, Delphes ``SmearTowerCenter``).  ``centered`` (pitch^2/12): truth at the centre.
    sin(theta) = 0 (a pole) gives zero angular size, not NaN.
    """
    if convention not in TOWER_VARIANCE_DIVISOR:
        raise ValueError(f"tower convention must be one of {sorted(TOWER_VARIANCE_DIVISOR)}")
    return (np.asarray(sin_theta, dtype=float) * float(pitch)
            / math.sqrt(TOWER_VARIANCE_DIVISOR[convention]))


def energy_terms(design):
    """(stochastic, constant, electronics) with the defaults of ``calo_designs.attach``."""
    return (float(design.get("stochastic", 0.03)), float(design.get("constant", 0.005)),
            float(design.get("electronics", 0.002)))


def direction_kind(design):
    """Direction-noise class, in the precedence order of ``calo_emulation.h::smear_cluster``."""
    if "angular_a" in design and float(design["angular_a"]) >= 0.0:
        return "energy_dependent_gaussian"
    angular = float(design.get("angular", -1.0))
    if design.get("merge_mode", "tower") == "tower" and angular < 0.0:
        return "tower_uniform"
    if angular > 0.0:
        return "gaussian"
    return "none"


def direction_sigma(design, energy, sin_theta, convention="marginal"):
    """Per-tangent-component direction sigma [rad] of a design at the given photon energy/polar angle."""
    kind = direction_kind(design)
    e = np.asarray(energy, dtype=float)
    s = np.asarray(sin_theta, dtype=float)
    shape = np.broadcast(e, s).shape
    if kind == "energy_dependent_gaussian":
        a = float(design["angular_a"])
        b = float(design.get("angular_b", 0.0))
        c = float(design.get("angular_c", 0.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            sigma = 1e-3 * np.sqrt(a * a / e + b * b / (e * e) + c * c)
        return np.broadcast_to(np.where(np.isfinite(e) & (e > 0.0), sigma, np.nan), shape).copy()
    if kind == "tower_uniform":
        return np.broadcast_to(
            tower_direction_sigma(s, design.get("merge_size", 0.02), convention), shape).copy()
    if kind == "gaussian":
        return np.full(shape, float(design["angular"]))
    return np.zeros(shape)


def unit_vectors(p):
    """Unit vectors of 3-vectors (last axis); NaN rows for zero or non-finite input."""
    p = np.asarray(p, dtype=float)
    norm = np.linalg.norm(p, axis=-1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = p / norm
    return np.where(np.isfinite(norm) & (norm > 0.0), u, np.nan)


def sin_theta(p):
    """Sine of the polar angle of 3-vectors; zero length gives NaN."""
    p = np.asarray(p, dtype=float)
    norm = np.linalg.norm(p, axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(norm > 0.0, np.hypot(p[..., 0], p[..., 1]) / norm, np.nan)


def opening_geometry(p1, p2):
    """(sin^2(psi/2), cos^2(psi/2)) of two 3-vectors via |n1 -+ n2|^2/4: exact at psi = 0 and psi = pi."""
    n1, n2 = unit_vectors(p1), unit_vectors(p2)
    return (0.25 * np.sum((n1 - n2) ** 2, axis=-1), 0.25 * np.sum((n1 + n2) ** 2, axis=-1))


def make_kinematics(p1, p2, e1=None, e2=None):
    """Kinematic inputs of the propagation; energies default to |p| (massless photons)."""
    p1, p2 = np.asarray(p1, dtype=float), np.asarray(p2, dtype=float)
    e1 = np.linalg.norm(p1, axis=-1) if e1 is None else np.asarray(e1, dtype=float)
    e2 = np.linalg.norm(p2, axis=-1) if e2 is None else np.asarray(e2, dtype=float)
    s2h, c2h = opening_geometry(p1, p2)
    return {"e1": e1, "e2": e2, "sin1": sin_theta(p1), "sin2": sin_theta(p2), "s2h": s2h, "c2h": c2h}


def slice_kinematics(kin, index):
    return {key: value[index] for key, value in kin.items()}


def propagate_mass(e1, e2, s2h, c2h, rel1, rel2, sig1, sig2, linear_limit=LINEAR_LIMIT):
    """First-order sigma(m) for independent energy and tangent-plane direction fluctuations.

    sigma_m^2 = E1 E2 [ sin^2(psi/2) (rel1^2 + rel2^2) + cos^2(psi/2) (sig1^2 + sig2^2) ]  (finite at every
    psi).  ``mass`` is the massless pair mass 2 sqrt(E1 E2) sin(psi/2); ``relative`` is sigma_m/m (inf at
    m = 0).  ``nonlinearity`` = sqrt(sig1^2 + sig2^2)/(2 sin(psi/2)) is a heuristic indicator, not a bound:
    the direction noise over the opening angle, which equals noise/psi only approximately (small psi); it is
    inf for parallel photons and tends to noise/2 at psi = pi.  ``linear_regime`` requires it and both
    energy resolutions below ``linear_limit``.  Invalid inputs (E <= 0, non-finite) give NaN and ``valid``
    False.
    """
    arrays = np.broadcast_arrays(*(np.asarray(v, dtype=float) for v in
                                   (e1, e2, s2h, c2h, rel1, rel2, sig1, sig2)))
    e1, e2, s2h, c2h, rel1, rel2, sig1, sig2 = arrays
    valid = (np.isfinite(e1) & (e1 > 0.0) & np.isfinite(e2) & (e2 > 0.0) & np.isfinite(s2h)
             & np.isfinite(c2h) & np.isfinite(rel1) & np.isfinite(rel2) & np.isfinite(sig1)
             & np.isfinite(sig2))
    nan = np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        prod = e1 * e2
        var_energy = prod * s2h * (rel1 ** 2 + rel2 ** 2)
        var_angle = prod * c2h * (sig1 ** 2 + sig2 ** 2)
        mass = 2.0 * np.sqrt(prod * s2h)
        noise = np.sqrt(sig1 ** 2 + sig2 ** 2)
        nonlinearity = np.where(noise == 0.0, 0.0, noise / (2.0 * np.sqrt(s2h)))
        sigma = np.sqrt(var_energy + var_angle)
        relative = np.where(mass > 0.0, sigma / mass, np.inf)
    return {
        "valid": valid,
        "mass": np.where(valid, mass, nan),
        "sigma": np.where(valid, sigma, nan),
        "sigma_energy": np.sqrt(np.where(valid, var_energy, nan)),
        "sigma_angle": np.sqrt(np.where(valid, var_angle, nan)),
        "relative": np.where(valid, relative, nan),
        "nonlinearity": np.where(valid, nonlinearity, nan),
        "linear_regime": valid & (nonlinearity < linear_limit)
                         & (np.maximum(rel1, rel2) < linear_limit),
    }


def second_order_mean_shift(mass, sigma, s2h, c2h, sig1, sig2):
    """Relative second-order mean shift of m: (1/2) B - (1/2) (sigma_m/m)^2.

    B = (sig1^2 + sig2^2) cos(psi)/(1 - cos(psi)) is the angular-nonlinearity bias of <m^2> (the mean of a
    unit vector with isotropic tangent noise s is n (1 - s^2)); the second term is the Jensen correction of
    the square root.  Undefined (NaN/inf) at psi = 0 where the linearisation is invalid.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        noise2 = np.asarray(sig1, dtype=float) ** 2 + np.asarray(sig2, dtype=float) ** 2
        bias = np.where(noise2 == 0.0, 0.0, noise2 * (c2h - s2h) / (2.0 * s2h))
        return 0.5 * bias - 0.5 * (np.asarray(sigma, dtype=float) / np.asarray(mass, dtype=float)) ** 2


def predict(model, kin, convention="marginal", stochastic_factor=1.0, constant_factor=1.0,
            angular_factor=1.0):
    """Propagate a design (or the nominal card) at the given kinematics; factors are hypothetical stress."""
    stochastic, constant, electronics = energy_terms(model)
    rel1 = energy_resolution(kin["e1"], stochastic * stochastic_factor, constant * constant_factor,
                             electronics)
    rel2 = energy_resolution(kin["e2"], stochastic * stochastic_factor, constant * constant_factor,
                             electronics)
    sig1 = angular_factor * direction_sigma(model, kin["e1"], kin["sin1"], convention)
    sig2 = angular_factor * direction_sigma(model, kin["e2"], kin["sin2"], convention)
    out = propagate_mass(kin["e1"], kin["e2"], kin["s2h"], kin["c2h"], rel1, rel2, sig1, sig2)
    out.update(rel1=rel1, rel2=rel2, sig1=sig1, sig2=sig2, s2h=kin["s2h"], c2h=kin["c2h"])
    return out


# --------------------------------------------------------------------------------------------------
# Statistics: event-cluster bootstrap with replica weights, mixture widths
# --------------------------------------------------------------------------------------------------

def rng_seed(seed, *labels):
    """Independent, reproducible stream per (seed, labels)."""
    return np.random.SeedSequence([int(seed)] + [zlib.crc32(str(label).encode()) for label in labels])


def bootstrap_weights(event_ids, replicas, seed_sequence):
    """(replicas, rows) integer weights of an event-cluster bootstrap (all rows of a drawn event repeat)."""
    _, inverse = np.unique(np.asarray(event_ids), return_inverse=True)
    inverse = np.asarray(inverse).reshape(-1)
    n_events = int(inverse.max()) + 1 if inverse.size else 0
    rng = np.random.default_rng(seed_sequence)
    counts = rng.multinomial(n_events, np.full(n_events, 1.0 / n_events), size=int(replicas))
    return counts[:, inverse].astype(float)


def weighted_percentile(values, weights, percentiles):
    """``np.percentile(method='linear')`` of the sample in which row i appears weights[b, i] times.

    ``weights`` holds non-negative integers, shape (replicas, rows); returns (replicas, len(percentiles)).
    """
    v = np.asarray(values, dtype=float)
    order = np.argsort(v, kind="stable")
    v = v[order]
    w = np.atleast_2d(weights)[:, order]
    cum = np.cumsum(w, axis=1)
    total = cum[:, -1]
    out = np.empty((w.shape[0], len(percentiles)))
    for k, q in enumerate(percentiles):
        pos = (q / 100.0) * (total - 1.0)
        lo = np.floor(pos)
        hi = np.minimum(lo + 1.0, total - 1.0)
        x_lo = v[(cum <= lo[:, None]).sum(axis=1)]
        x_hi = v[(cum <= hi[:, None]).sum(axis=1)]
        out[:, k] = x_lo + (pos - lo) * (x_hi - x_lo)
    return out


def sample_statistics(values, weights):
    """Per-replica location/width statistics: median, mean, std (ddof=0), half68, sigma_iqr."""
    x = np.asarray(values, dtype=float)
    w = np.atleast_2d(weights)
    pct = weighted_percentile(x, w, [HALF68_PERCENTILES[0], 25.0, 50.0, 75.0, HALF68_PERCENTILES[1]])
    total = w.sum(axis=1)
    mean = (w @ x) / total
    var = np.maximum((w @ (x * x)) / total - mean * mean, 0.0)
    return {"median": pct[:, 2], "mean": mean, "std": np.sqrt(var),
            "half68": 0.5 * (pct[:, 4] - pct[:, 0]), "sigma_iqr": (pct[:, 3] - pct[:, 1]) / IQR_TO_SIGMA}


def _se(replicas):
    return float(np.std(replicas, ddof=1)) if len(replicas) > 1 else None


def tail_fractions(values, center, scale, multiples=(2.5, 4.0)):
    """Fraction of rows beyond center -+ k*scale (Gaussian: 1.24 % at 2.5 and 6e-5 at 4, both sides)."""
    x = np.asarray(values, dtype=float)
    out = {}
    for k in multiples:
        key = str(k).replace(".", "p")
        out[f"low_{key}"] = float(np.mean(x < center - k * scale)) if x.size else None
        out[f"high_{key}"] = float(np.mean(x > center + k * scale)) if x.size else None
    return out


def distribution(values, weights):
    """Statistics of ``values`` with event-bootstrap errors (unit of ``values``)."""
    x = np.asarray(values, dtype=float)
    if x.size < 2:
        return {"n": int(x.size)}
    point = sample_statistics(x, np.ones((1, x.size)))
    boot = sample_statistics(x, weights)
    out = {"n": int(x.size)}
    for key in STAT_KEYS:
        out[key] = float(point[key][0])
        out[key + "_se"] = _se(boot[key])
    out["tails"] = tail_fractions(x, point["median"][0], point["sigma_iqr"][0])
    return out


def mixture_half_width(sigma, weights=None, coverage=ONE_SIGMA, grid_points=801):
    """Half-width h with P(|X| < h) = coverage for X ~ weighted mixture of N(0, sigma_i^2).

    ``weights`` None gives a scalar; shape (rows,) a scalar; shape (replicas, rows) a vector.  The mixture
    is never wider than its widest component, which bounds the search grid.
    """
    sigma = np.asarray(sigma, dtype=float)
    batch = weights is not None and np.ndim(weights) == 2
    w = np.ones((1, sigma.size)) if weights is None else np.atleast_2d(np.asarray(weights, dtype=float))
    ok = np.isfinite(sigma) & (sigma >= 0.0)
    sig, w = sigma[ok], w[:, ok]
    if sig.size == 0 or not np.any(sig > 0.0):
        return np.full(w.shape[0], np.nan) if batch else float("nan")
    grid = np.linspace(0.0, float(ndtri(0.5 * (1.0 + coverage)) * sig.max()), grid_points)
    with np.errstate(divide="ignore", invalid="ignore"):
        cdf = np.where(sig[:, None] > 0.0, erf(grid[None, :] / (math.sqrt(2.0) * sig[:, None])), 1.0)
    prob = (w @ cdf) / w.sum(axis=1, keepdims=True)
    idx = np.clip((prob < coverage).sum(axis=1), 1, grid_points - 1)
    rows = np.arange(prob.shape[0])
    lo, hi = prob[rows, idx - 1], prob[rows, idx]
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(hi > lo, (coverage - lo) / (hi - lo), 0.0)
    half = grid[idx - 1] + frac * (grid[idx] - grid[idx - 1])
    return half if batch else float(half[0])


def weighted_rms(sigma, weights):
    sigma = np.asarray(sigma, dtype=float)
    w = np.atleast_2d(weights)
    return np.sqrt((w @ (sigma * sigma)) / w.sum(axis=1))


def pull_statistics(z, weights):
    """Mean, rms, robust sigma and +-k sigma coverage of z = residual/predicted sigma."""
    z = np.asarray(z, dtype=float)
    ones = np.ones((1, z.size))

    def block(w):
        total = w.sum(axis=1)
        pct = weighted_percentile(z, w, [25.0, 75.0])
        out = {"mean": (w @ z) / total, "rms": np.sqrt((w @ (z * z)) / total),
               "sigma_iqr": (pct[:, 1] - pct[:, 0]) / IQR_TO_SIGMA}
        for k in (1, 2, 3):
            out[f"coverage_{k}sigma"] = (w @ (np.abs(z) < k)) / total
        return out

    point, boot = block(ones), block(weights)
    out = {"n": int(z.size)}
    for key, value in point.items():
        out[key] = float(value[0])
        out[key + "_se"] = _se(boot[key])
    out["gaussian_coverage"] = {f"{k}sigma": math.erf(k / math.sqrt(2.0)) for k in (1, 2, 3)}
    return out


# --------------------------------------------------------------------------------------------------
# Double-sided Crystal Ball core/tail fit (same parametrisation as limit_reach.dscb_pdf)
# --------------------------------------------------------------------------------------------------

ALPHA_BOUNDS = (0.3, 8.0)
N_BOUNDS = (1.05, 150.0)
TAIL_MIN_EVENTS = 10
TAIL_MIN_DELTA_NLL = 4.0
HESSIAN_RELATIVE_FLOOR = 1e-9                # smallest/largest Hessian eigenvalue below which it counts as singular


def dscb_pdf(x, mu, sigma, alpha_l, n_l, alpha_r, n_r):
    """Unnormalised DSCB (peak 1): Gaussian core with power-law tails below -alpha_l and above alpha_r."""
    t = (np.atleast_1d(np.asarray(x, dtype=float)) - mu) / sigma
    out = np.exp(-0.5 * t * t)
    low, high = t < -alpha_l, t > alpha_r
    out[low] = np.exp(n_l * np.log(n_l / alpha_l) - 0.5 * alpha_l ** 2
                      - n_l * np.log(n_l / alpha_l - alpha_l - t[low]))
    out[high] = np.exp(n_r * np.log(n_r / alpha_r) - 0.5 * alpha_r ** 2
                       - n_r * np.log(n_r / alpha_r - alpha_r + t[high]))
    return out


def _bounded(u, bounds):
    return bounds[0] + (bounds[1] - bounds[0]) * expit(u)


def _unbounded(value, bounds):
    f = (value - bounds[0]) / (bounds[1] - bounds[0])
    return math.log(f / (1.0 - f))


def _dscb_unpack(p):
    return (p[0], math.exp(p[1]), _bounded(p[2], ALPHA_BOUNDS), _bounded(p[3], N_BOUNDS),
            _bounded(p[4], ALPHA_BOUNDS), _bounded(p[5], N_BOUNDS))


def _numeric_hessian(func, x, steps):
    n = len(x)
    hess = np.empty((n, n))
    f0 = func(x)
    for i in range(n):
        for j in range(i, n):
            if i == j:
                hp, hm = x.copy(), x.copy()
                hp[i] += steps[i]
                hm[i] -= steps[i]
                hess[i, i] = (func(hp) - 2.0 * f0 + func(hm)) / steps[i] ** 2
            else:
                pp, pm, mp, mm = x.copy(), x.copy(), x.copy(), x.copy()
                pp[i] += steps[i]; pp[j] += steps[j]
                pm[i] += steps[i]; pm[j] -= steps[j]
                mp[i] -= steps[i]; mp[j] += steps[j]
                mm[i] -= steps[i]; mm[j] -= steps[j]
                hess[i, j] = hess[j, i] = (func(pp) - func(pm) - func(mp) + func(mm)) / (
                    4.0 * steps[i] * steps[j])
    return hess


def fit_dscb(masses, fit_range=FIT_RANGE, grid_points=4001):
    """Unbinned DSCB fit in the strict fit range with explicit limited-fit diagnostics.

    The fit is float64, bounded (alpha in [0.3, 8], n in [1.05, 150]) and restarted once.  A fit is
    ``limited`` when the optimiser did not converge or moved on restart, a tail parameter sits on its
    bound (the power-law tail is then not constrained: Gaussian limit or unbounded tail), a tail holds
    fewer than 10 rows, the DSCB improves the NLL of the Gaussian limit by less than 4, or the numerical
    Hessian is not positive definite or is ill-conditioned.  ``se`` (core errors marginalised over the tail
    shape, from the full covariance) exists only for a well-conditioned Hessian with no parameter on a
    bound; ``se_core_fixed_tails`` is the conditional error of (mu, sigma) with the tail shape held fixed.
    """
    from scipy.optimize import minimize

    lo, hi = float(fit_range[0]), float(fit_range[1])
    x = np.asarray(masses, dtype=float)
    x = x[np.isfinite(x) & (x > lo) & (x < hi)]
    if x.size < 20:
        return {"n_fit": int(x.size), "fitted": False, "limited": True,
                "limited_reasons": ["fewer than 20 candidates in the fit range"]}
    grid = np.linspace(lo, hi, grid_points)

    def nll_of(p, fixed_tails=False):
        mu, sigma, al, nl, ar, nr = _dscb_unpack(p)
        if fixed_tails:
            al, nl, ar, nr = ALPHA_BOUNDS[1], N_BOUNDS[1], ALPHA_BOUNDS[1], N_BOUNDS[1]
        norm = np.trapezoid(dscb_pdf(grid, mu, sigma, al, nl, ar, nr), grid)
        value = dscb_pdf(x, mu, sigma, al, nl, ar, nr) / norm
        return float(-np.sum(np.log(np.maximum(value, 1e-300))))

    median = float(np.median(x))
    width = max(float(np.subtract(*np.percentile(x, [75, 25])) / IQR_TO_SIGMA), 1e-4)
    x0 = np.array([median, math.log(width), _unbounded(1.5, ALPHA_BOUNDS), _unbounded(3.0, N_BOUNDS),
                   _unbounded(1.5, ALPHA_BOUNDS), _unbounded(3.0, N_BOUNDS)])
    options = {"maxiter": 6000, "maxfev": 6000, "xatol": 1e-6, "fatol": 1e-6}
    first = minimize(nll_of, x0, method="Nelder-Mead", options=options)
    second = minimize(nll_of, first.x, method="Nelder-Mead", options=options)
    best = second if second.fun <= first.fun else first
    restart_gain = float(first.fun - second.fun)
    gauss = minimize(lambda q: nll_of(np.concatenate([q, x0[2:]]), fixed_tails=True), best.x[:2],
                     method="Nelder-Mead", options=options)

    mu, sigma, al, nl, ar, nr = _dscb_unpack(best.x)
    pdf = dscb_pdf(grid, mu, sigma, al, nl, ar, nr)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(grid))])
    cdf /= cdf[-1]
    t = (x - mu) / sigma
    observed_low, observed_high = int(np.sum(t < -al)), int(np.sum(t > ar))
    bounds_hit = []
    for name, u, bounds in (("alpha_l", best.x[2], ALPHA_BOUNDS), ("n_l", best.x[3], N_BOUNDS),
                            ("alpha_r", best.x[4], ALPHA_BOUNDS), ("n_r", best.x[5], N_BOUNDS)):
        f = float(expit(u))
        if f < 1e-3:
            bounds_hit.append(f"{name}_lower")
        elif f > 1.0 - 1e-3:
            bounds_hit.append(f"{name}_upper")
    steps = np.array([1e-3 * sigma, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3])
    hessian = _numeric_hessian(nll_of, best.x.copy(), steps)
    eigenvalues = np.linalg.eigvalsh(hessian)
    positive = bool(np.all(np.isfinite(eigenvalues)) and eigenvalues.min() > 0.0)
    conditioned = positive and bool(eigenvalues.min() > HESSIAN_RELATIVE_FLOOR * eigenvalues.max())
    se = None
    if conditioned and not bounds_hit:
        cov = np.linalg.inv(hessian)
        se = {"mu": float(math.sqrt(cov[0, 0])), "sigma": float(sigma * math.sqrt(cov[1, 1]))}
    se_core = None
    core = hessian[:2, :2]
    if np.all(np.isfinite(core)) and np.linalg.eigvalsh(core).min() > 0.0:
        cov_core = np.linalg.inv(core)
        se_core = {"mu": float(math.sqrt(cov_core[0, 0])), "sigma": float(sigma * math.sqrt(cov_core[1, 1]))}
    delta_nll = float(gauss.fun - best.fun)
    reasons = []
    if not (first.success and second.success):
        reasons.append("optimizer_not_converged")
    if restart_gain > 0.1:
        reasons.append(f"restart_improved_nll_by_{restart_gain:.3g}")
    reasons += [f"tail_parameter_on_bound:{name}" for name in bounds_hit]
    for side, count in (("low", observed_low), ("high", observed_high)):
        if count < TAIL_MIN_EVENTS:
            reasons.append(f"fewer_than_{TAIL_MIN_EVENTS}_rows_in_{side}_tail({count})")
    if delta_nll < TAIL_MIN_DELTA_NLL:
        reasons.append("tails_not_significant_against_gaussian_limit")
    if not positive:
        reasons.append("hessian_not_positive_definite")
    elif not conditioned:
        reasons.append("hessian_ill_conditioned")
    return {
        "n_fit": int(x.size), "fitted": True, "converged": bool(first.success and second.success),
        "mu": float(mu), "sigma": float(sigma), "alpha_l": float(al), "n_l": float(nl),
        "alpha_r": float(ar), "n_r": float(nr), "nll": float(best.fun),
        "restart_nll_improvement": restart_gain, "gaussian_limit_nll_minus_dscb": delta_nll,
        "tail_rows_observed": {"low": observed_low, "high": observed_high},
        "tail_probability_fitted": {"low": float(np.interp(mu - al * sigma, grid, cdf)),
                                   "high": float(1.0 - np.interp(mu + ar * sigma, grid, cdf))},
        "parameters_on_bound": bounds_hit, "hessian_positive_definite": positive,
        "hessian_well_conditioned": conditioned, "se": se, "se_core_fixed_tails": se_core,
        "limited": bool(reasons), "limited_reasons": reasons,
    }


def compare_dscb(nominal, design):
    """Nominal-versus-design core and tail comparison (the two fits use the same rows)."""
    out = {"both_fitted": bool(nominal.get("fitted") and design.get("fitted"))}
    if not out["both_fitted"]:
        return out
    out["delta_mu_mev"] = 1e3 * (design["mu"] - nominal["mu"])
    out["sigma_ratio"] = design["sigma"] / nominal["sigma"]
    out["delta_mu_mev_se"] = out["sigma_ratio_se"] = out["errors_basis"] = None
    for basis, key in (("full_covariance", "se"), ("core_with_tail_shape_fixed", "se_core_fixed_tails")):
        if nominal.get(key) and design.get(key):
            out["errors_basis"] = basis
            out["delta_mu_mev_se"] = 1e3 * math.hypot(nominal[key]["mu"], design[key]["mu"])
            out["sigma_ratio_se"] = out["sigma_ratio"] * math.hypot(
                nominal[key]["sigma"] / nominal["sigma"], design[key]["sigma"] / design["sigma"])
            out["errors_note"] = ("quadrature sum of the two independent-fit errors; the paired masses are "
                                  "positively correlated (see centered_mass_correlation), so these are "
                                  "conservative")
            break
    for side in ("low", "high"):
        out[f"tail_probability_{side}_difference"] = (
            design["tail_probability_fitted"][side] - nominal["tail_probability_fitted"][side])
    out["either_limited"] = bool(nominal["limited"] or design["limited"])
    return out


# --------------------------------------------------------------------------------------------------
# Design tables, hashes, file provenance
# --------------------------------------------------------------------------------------------------

def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def file_record(path):
    path = Path(path)
    return {"path": str(path), "resolved_path": str(path.resolve()), "size_bytes": path.stat().st_size,
            "sha256": file_sha256(path)}


def load_design_table(path):
    path = Path(path)
    data = json.loads(path.read_text())
    version = data.get("version")
    record = file_record(path)
    record.update(version=version, label=f"calo_designs_{version}" if version else path.stem,
                  designs=[{k: v for k, v in d.items() if k != "note"} for d in data["designs"]])
    return record


def resolve_design_table(file_design_names, table_path=None, repo=REPO, candidates=DESIGN_TABLES):
    """Return (table, match). Without ``table_path`` the unique repo table whose name set equals the file's."""
    names = set(file_design_names)
    if table_path is not None:
        table = load_design_table(table_path)
        table_names = {d["name"] for d in table["designs"]}
        match = {"how": "explicit", "exact_name_set": table_names == names,
                 "designs_in_table_not_in_file": sorted(table_names - names),
                 "designs_in_file_not_in_table": sorted(names - table_names)}
        return table, match
    found = []
    for relative in candidates:
        table = load_design_table(Path(repo) / relative)
        if {d["name"] for d in table["designs"]} == names:
            found.append(table)
    if len(found) != 1:
        raise ValueError(f"cannot label the design config of this file: {len(found)} of the tables "
                         f"{list(candidates)} match the design branches {sorted(names)}; pass --design-table")
    return found[0], {"how": "branch_name_set_equals_table", "exact_name_set": True,
                      "designs_in_table_not_in_file": [], "designs_in_file_not_in_table": []}


def reco_config_record(path, table):
    """Provenance of the reco config that points at the design table (compared by resolved path)."""
    path = Path(path)
    record = file_record(path)
    value = json.loads(path.read_text()).get("calo_designs")
    if isinstance(value, str):
        points_to = (REPO / value).resolve()
        record["calo_designs"] = value
        record["calo_designs_matches_table"] = points_to == Path(table["resolved_path"])
    else:
        record["calo_designs"] = "inline" if value else None
        record["calo_designs_matches_table"] = None
    return record


_MASK64 = 0xFFFFFFFFFFFFFFFF
_MUL = ((0xC6A4A793 << 32) + 0x5BD1E995) & _MASK64


def libstdcxx_string_hash(text):
    """64-bit ``std::hash<std::string>`` of libstdc++ (``_Hash_bytes``, seed 0xc70f6907)."""
    data = text.encode()
    length = len(data)
    aligned = length & ~7

    def mix(v):
        return (v ^ (v >> 47)) & _MASK64

    value = (0xC70F6907 ^ ((length * _MUL) & _MASK64)) & _MASK64
    for i in range(0, aligned, 8):
        chunk = (mix((int.from_bytes(data[i:i + 8], "little") * _MUL) & _MASK64) * _MUL) & _MASK64
        value = ((value ^ chunk) * _MUL) & _MASK64
    if length & 7:
        value = ((value ^ int.from_bytes(data[aligned:], "little")) * _MUL) & _MASK64
    return mix((mix(value) * _MUL) & _MASK64)


def match_input_file_hash(stored_hash, source_path, tree="events"):
    """Which ``prefix + path + '/' + tree`` string reproduces the 32-bit hash of ``input_entry.py``."""
    paths = []
    for candidate in (str(source_path), str(Path(source_path).absolute()), str(Path(source_path).resolve())):
        if candidate not in paths:
            paths.append(candidate)
    for path in paths:
        for prefix in ("root://eoslhcb.cern.ch/", "", "file://"):
            text = f"{prefix}{path}/{tree}"
            if (libstdcxx_string_hash(text) & 0xFFFFFFFF) == int(stored_hash):
                return text
    return None


# --------------------------------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------------------------------

@dataclass
class Stage1:
    path: str
    entries: int
    processed: int
    selected: int
    design_names: list
    rows_per_entry: np.ndarray       # candidates per tree entry
    columns: dict                    # flat per-row arrays, native dtypes
    event_entry: np.ndarray          # per entry
    input_entry: object              # per entry, or None
    input_file_hash: object          # per entry, or None
    reco_mc_index: np.ndarray        # per reco particle, concatenated over entries
    reco_counts: np.ndarray          # reco particles per entry

    @property
    def entry_of_row(self):
        return np.repeat(np.arange(self.entries), self.rows_per_entry)


@dataclass
class Stage0:
    path: str
    entries: int
    arrays: dict                     # awkward arrays, one value per entry


def _flat(array):
    import awkward as ak
    return ak.to_numpy(ak.flatten(array))


def read_stage1(path, tree="events"):
    import awkward as ak
    import uproot

    path = str(path)
    with uproot.open(path) as source:
        if tree not in source:
            raise KeyError(f"{path} has no {tree!r} tree")
        processed = int(source["eventsProcessed"].value)
        selected = int(source["eventsSelected"].value)
        t = source[tree]
        keys = list(t.keys())
        design_names = [k[len("gg_mass_calo_"):] for k in keys if k.startswith("gg_mass_calo_")]
        required = list(ROW_BRANCHES) + ["event_entry", "reco_mc_index"]
        missing = [b for b in required if b not in keys]
        if missing:
            raise KeyError(f"{path} lacks required branches {missing}")
        wanted = list(required)
        wanted += [b for b in ("input_entry", "input_file_hash") if b in keys]
        for name in design_names:
            wanted += [b for b in (f"gg_mass_calo_{name}", f"gg_gamma_e_calo_{name}",
                                   f"gg_gamma_nmerged_calo_{name}") if b in keys]
        arrays = t.arrays(wanted, library="ak")
        entries = int(t.num_entries)
    rows_per_entry = ak.to_numpy(ak.num(arrays["gg_mass"])).astype(np.int64)
    columns = {}
    for name in wanted:
        if name in ("event_entry", "input_entry", "input_file_hash", "reco_mc_index"):
            continue
        counts = ak.to_numpy(ak.num(arrays[name]))
        if not np.array_equal(counts, rows_per_entry):
            raise ValueError(f"{path}: {name} is not aligned with gg_mass per entry")
        columns[name] = _flat(arrays[name])
    stage1 = Stage1(
        path=path, entries=entries, processed=processed, selected=selected, design_names=design_names,
        rows_per_entry=rows_per_entry, columns=columns,
        event_entry=ak.to_numpy(arrays["event_entry"]).astype(np.int64),
        input_entry=(ak.to_numpy(arrays["input_entry"]).astype(np.int64)
                     if "input_entry" in arrays.fields else None),
        input_file_hash=(ak.to_numpy(arrays["input_file_hash"]).astype(np.int64)
                         if "input_file_hash" in arrays.fields else None),
        reco_mc_index=_flat(arrays["reco_mc_index"]).astype(np.int64),
        reco_counts=ak.to_numpy(ak.num(arrays["reco_mc_index"])).astype(np.int64))
    if stage1.selected != stage1.entries:
        raise ValueError(f"{path}: eventsSelected={stage1.selected} but the tree has {stage1.entries} entries")
    return stage1


def read_stage0(path, tree="events"):
    import uproot

    path = str(path)
    with uproot.open(path) as source:
        if tree not in source:
            raise KeyError(f"{path} has no {tree!r} tree")
        t = source[tree]
        keys = set(t.keys(recursive=True))
        missing = [b for b in STAGE0_BRANCHES.values() if b not in keys]
        if missing:
            raise KeyError(f"{path} lacks Stage-0 branches {missing}")
        if t.num_entries > MAX_PROCESSED_EVENTS:
            raise ValueError(f"{path}: {t.num_entries} events exceed the {MAX_PROCESSED_EVENTS}-event pilot cap")
        arrays = t.arrays(list(STAGE0_BRANCHES.values()), library="ak")
        entries = int(t.num_entries)
    return Stage0(path=path, entries=entries,
                  arrays={key: arrays[branch] for key, branch in STAGE0_BRANCHES.items()})


# --------------------------------------------------------------------------------------------------
# Exact event identity and truth photons
# --------------------------------------------------------------------------------------------------

def _offsets(counts):
    counts = np.asarray(counts, dtype=np.int64)
    return np.cumsum(counts) - counts


def jagged_gather(flat, offsets, counts, entry, index, fill=np.nan):
    """flat[offsets[entry] + index] as float64; ``fill`` and ok=False where index is out of range."""
    index = np.asarray(index, dtype=np.int64)
    ok = (index >= 0) & (index < counts[entry])
    out = np.full(index.shape, fill, dtype=float)
    out[ok] = flat[offsets[entry[ok]] + index[ok]]
    return out, ok


def reco_mc_link_table(assoc_reco_flat, assoc_mc_flat, n_assoc, n_reco, n_mc, mc_status_flat):
    """Vectorised ``reco_mc_index``: a reco particle keeps its MC link only if both sides are linked once
    and the MC particle has generatorStatus 1 (the association is valid only for in-range indices)."""
    n_events = len(n_reco)
    event = np.repeat(np.arange(n_events), n_assoc)
    rr = np.asarray(assoc_reco_flat, dtype=np.int64)
    mm = np.asarray(assoc_mc_flat, dtype=np.int64)
    ok = (rr >= 0) & (mm >= 0) & (rr < n_reco[event]) & (mm < n_mc[event])
    reco_off, mc_off = _offsets(n_reco), _offsets(n_mc)
    rkey = reco_off[event[ok]] + rr[ok]
    mkey = mc_off[event[ok]] + mm[ok]
    reco_links = np.bincount(rkey, minlength=int(n_reco.sum()))
    mc_links = np.bincount(mkey, minlength=int(n_mc.sum()))
    linked = np.full(int(n_reco.sum()), -1, dtype=np.int64)
    linked[rkey] = mm[ok]
    event_of_reco = np.repeat(np.arange(n_events), n_reco)
    has = linked >= 0
    key = mc_off[event_of_reco] + np.where(has, linked, 0)
    unique = (reco_links == 1) & has & (mc_links[key] == 1) & (mc_status_flat[key] == 1)
    return np.where(unique, linked, -1)


def impact_direction(p, vertex, radius=ECAL_FRONT_FACE_MM[0], half_length=ECAL_FRONT_FACE_MM[1]):
    """Unit vector from the origin to the straight-line ECAL front-face impact (``calo_emulation.h::impact``)."""
    u = unit_vectors(p)
    v = np.asarray(vertex, dtype=float)
    a = u[:, 0] ** 2 + u[:, 1] ** 2
    b = 2.0 * (v[:, 0] * u[:, 0] + v[:, 1] * u[:, 1])
    c = v[:, 0] ** 2 + v[:, 1] ** 2 - radius ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(a > 1e-12, (-b + np.sqrt(np.maximum(b * b - 4.0 * a * c, 0.0))) / (2.0 * a), 1e12)
        barrel_z = v[:, 2] + t * u[:, 2]
        t = np.where(np.abs(barrel_z) > half_length,
                     (np.where(u[:, 2] > 0.0, half_length, -half_length) - v[:, 2]) / u[:, 2], t)
    return unit_vectors(v + t[:, None] * u)


def validate_identity(stage1, stage0, source_hash_text=None):
    """Exact event identity through ``input_entry``; returns (identity record, truth arrays or None).

    Validated means: unique in-range entries, equal reco-particle counts, bit-identical candidate photon
    4-vectors, bit-identical per-reco-particle ``reco_mc_index`` from ``MCRecoAssociations#0`` (reco) and
    ``#1`` (MC), and candidate photons inside the event's ``Photon`` list.  The input-file hash is
    reported separately.  Truth arrays are None unless validated.
    """
    import awkward as ak

    identity = {"mode": "unavailable", "validated": False, "failures": [], "checks": {}}
    if stage0 is None:
        identity["reason"] = "no Stage-0 file supplied"
        return identity, None
    if stage1.input_entry is None:
        identity["reason"] = "Stage-1 file has no input_entry branch (exact identity is not recoverable)"
        return identity, None
    identity["mode"] = "exact_input_entry"
    checks = identity["checks"]
    entry = stage1.input_entry
    checks["entries_unique"] = bool(np.unique(entry).size == entry.size)
    checks["entries_in_stage0_range"] = bool(entry.size == 0 or (entry.min() >= 0 and entry.max() < stage0.entries))
    checks["entries_monotonic_increasing"] = bool(np.all(np.diff(entry) > 0))
    checks["stage1_entries"] = int(entry.size)
    checks["stage0_entries"] = int(stage0.entries)
    if not (checks["entries_unique"] and checks["entries_in_stage0_range"]):
        identity["failures"].append("input_entry is not a unique in-range entry list")
        return identity, None

    sel = {key: value[entry] for key, value in stage0.arrays.items()}
    n_reco = ak.to_numpy(ak.num(sel["reco_energy"])).astype(np.int64)
    n_mc = ak.to_numpy(ak.num(sel["mc_pdg"])).astype(np.int64)
    n_par = ak.to_numpy(ak.num(sel["mc_parent_index"])).astype(np.int64)
    n_assoc = ak.to_numpy(ak.num(sel["assoc_reco"])).astype(np.int64)
    checks["association_sizes_equal"] = bool(np.array_equal(n_assoc, ak.to_numpy(ak.num(sel["assoc_mc"]))))
    checks["reco_counts_equal"] = bool(np.array_equal(n_reco, stage1.reco_counts))
    if not (checks["association_sizes_equal"] and checks["reco_counts_equal"]):
        identity["failures"].append("reco or association counts differ between Stage 1 and Stage 0")
        return identity, None

    reco_off, mc_off, par_off = _offsets(n_reco), _offsets(n_mc), _offsets(n_par)
    cols = stage1.columns
    ent = stage1.entry_of_row
    index = {k: cols[f"gg_photon{k}_index"].astype(np.int64) for k in (1, 2)}
    flat = {k: _flat(sel[k]).astype(float) for k in ("reco_energy", "reco_px", "reco_py", "reco_pz")}
    mismatches, out_of_range = 0, 0
    for k in (1, 2):
        for key, name in (("reco_energy", "energy"), ("reco_px", "px"), ("reco_py", "py"), ("reco_pz", "pz")):
            value, ok = jagged_gather(flat[key], reco_off, n_reco, ent, index[k])
            out_of_range += int(np.sum(~ok))
            mismatches += int(np.sum(~ok | (value != cols[f"gg_photon{k}_{name}"].astype(float))))
    checks["candidate_rows"] = int(ent.size)
    checks["photon_fourvector_components_compared"] = int(ent.size * 8)
    checks["photon_fourvector_mismatches"] = mismatches
    checks["photon_index_out_of_range"] = out_of_range

    mc_status = _flat(sel["mc_status"]).astype(np.int64)
    recomputed = reco_mc_link_table(_flat(sel["assoc_reco"]), _flat(sel["assoc_mc"]), n_assoc, n_reco, n_mc,
                                    mc_status)
    swapped = reco_mc_link_table(_flat(sel["assoc_mc"]), _flat(sel["assoc_reco"]), n_assoc, n_reco, n_mc,
                                 mc_status)
    event_of_reco = np.repeat(np.arange(stage1.entries), n_reco)

    def mismatch_entries(table):
        bad = table != stage1.reco_mc_index
        return int(np.sum(np.bincount(event_of_reco[bad], minlength=stage1.entries) > 0))

    checks["association_direction"] = "MCRecoAssociations#0 = ReconstructedParticles index, #1 = MCParticle index"
    checks["reco_particles_compared"] = int(recomputed.size)
    checks["reco_mc_index_mismatch_entries"] = mismatch_entries(recomputed)
    checks["reco_mc_index_mismatch_entries_if_direction_swapped"] = mismatch_entries(swapped)

    key_stride = int(n_reco.max()) + 1 if n_reco.size else 1
    list_event = np.repeat(np.arange(stage1.entries), ak.to_numpy(ak.num(sel["photon_list"])))
    photon_keys = list_event * key_stride + _flat(sel["photon_list"]).astype(np.int64)
    in_list = np.ones(ent.size, dtype=bool)
    for k in (1, 2):
        in_list &= np.isin(ent * key_stride + index[k], photon_keys)
    checks["candidate_photons_not_in_photon_list"] = int(np.sum(~in_list))

    hash_record = {"stage1_values": None, "single_value": None, "matched_string": None}
    if stage1.input_file_hash is not None:
        values = np.unique(stage1.input_file_hash)
        hash_record["stage1_values"] = [int(v) for v in values]
        hash_record["single_value"] = bool(values.size == 1)
        if values.size == 1:
            hash_record["matched_string"] = match_input_file_hash(int(values[0]), stage0.path)
    checks["input_file_hash"] = hash_record

    if mismatches or out_of_range:
        identity["failures"].append("reconstructed photon 4-vectors differ from Stage 0 at input_entry")
    if checks["reco_mc_index_mismatch_entries"]:
        identity["failures"].append("reco_mc_index differs from the Stage-0 association recomputation")
    if checks["candidate_photons_not_in_photon_list"]:
        identity["failures"].append("candidate photons are not in the event's Photon list")
    if identity["failures"]:
        return identity, None

    truth = _truth_photons(stage1, sel, recomputed, reco_off, mc_off, par_off, n_mc, n_par, index)
    identity["validated"] = True
    checks["truth_rows"] = truth["checks"]
    return identity, truth


def _truth_photons(stage1, sel, reco_mc, reco_off, mc_off, par_off, n_mc, n_par, index):
    """True photon kinematics of every candidate row; NaN/False where the label has no usable truth."""
    cols = stage1.columns
    ent = stage1.entry_of_row
    rows = ent.size
    reco_counts = stage1.reco_counts
    flats = {k: _flat(sel[k]).astype(float) for k in
             ("mc_px", "mc_py", "mc_pz", "mc_mass", "mc_pdg", "mc_status", "mc_vx", "mc_vy", "mc_vz",
              "mc_parents_begin", "mc_parents_end")}
    parent_flat = _flat(sel["mc_parent_index"]).astype(np.int64)
    matched = cols["gg_truth_matched"] == 1
    photon, parents = {}, {}
    for k in (1, 2):
        mc_index, ok = jagged_gather(reco_mc.astype(float), reco_off, reco_counts, ent, index[k], fill=-1.0)
        mc_index = mc_index.astype(np.int64)
        usable = ok & (mc_index >= 0)
        info = {"mc_index": np.where(usable, mc_index, -1), "usable": usable}
        for name in ("mc_px", "mc_py", "mc_pz", "mc_pdg", "mc_status", "mc_vx", "mc_vy", "mc_vz",
                     "mc_parents_begin", "mc_parents_end"):
            info[name], _ = jagged_gather(flats[name], mc_off, n_mc, ent, info["mc_index"])
        first_parent, _ = jagged_gather(parent_flat.astype(float), par_off, n_par, ent,
                                        np.where(info["mc_parents_end"] > info["mc_parents_begin"],
                                                 np.nan_to_num(info["mc_parents_begin"], nan=-1.0), -1.0),
                                        fill=-1.0)
        parents[k] = first_parent.astype(np.int64)
        photon[k] = info
    parent_ok = (parents[1] >= 0) & (parents[1] == parents[2]) & (parents[1] == cols["gg_mc_index"].astype(np.int64))
    parent_mass, _ = jagged_gather(flats["mc_mass"], mc_off, n_mc, ent, parents[1])
    parent_pdg, _ = jagged_gather(flats["mc_pdg"], mc_off, n_mc, ent, parents[1])
    is_photon = np.ones(rows, dtype=bool)
    for k in (1, 2):
        is_photon &= photon[k]["usable"] & (photon[k]["mc_pdg"] == 22) & (photon[k]["mc_status"] == 1)
    available = matched & is_photon & parent_ok
    p = {k: np.stack([photon[k]["mc_px"], photon[k]["mc_py"], photon[k]["mc_pz"]], axis=1) for k in (1, 2)}
    vertex = {k: np.stack([photon[k]["mc_vx"], photon[k]["mc_vy"], photon[k]["mc_vz"]], axis=1) for k in (1, 2)}
    for k in (1, 2):
        p[k][~available] = np.nan
        vertex[k][~available] = np.nan
    kin = make_kinematics(p[1], p[2])
    mass_pair = 2.0 * np.sqrt(kin["e1"] * kin["e2"] * kin["s2h"])
    return {
        "available": available, "p1": p[1], "p2": p[2], "vertex1": vertex[1], "vertex2": vertex[2],
        "mass_pair": mass_pair, "parent_mass": np.where(available, parent_mass, np.nan),
        "parent_abs_pdg": np.where(available, np.abs(parent_pdg), np.nan),
        "checks": {
            "truth_matched_rows": int(matched.sum()),
            "matched_rows_with_unique_photon_links": int(np.sum(matched & photon[1]["usable"] & photon[2]["usable"])),
            "matched_rows_photon_status1_pdg22": int(np.sum(matched & is_photon)),
            "matched_rows_parent_consistent_with_gg_mc_index": int(np.sum(matched & parent_ok)),
            "matched_rows_available": int(available.sum()),
        },
    }


# --------------------------------------------------------------------------------------------------
# Paired selection and counts
# --------------------------------------------------------------------------------------------------

def classify_mass(mass):
    """(valid mask, invalid categories). The emulator writes -999 for a lost candidate."""
    m = np.asarray(mass, dtype=float)
    finite = np.isfinite(m)
    sentinel = finite & (m == -999.0)
    return finite & (m > 0.0), {"lost_sentinel_minus999": sentinel,
                                "nonpositive": finite & ~sentinel & (m <= 0.0), "nonfinite": ~finite}


def population(entry_of_row, event_entry, mask):
    """Candidate rows and unique events of a row mask, kept separate."""
    chosen = entry_of_row[mask]
    unique = np.unique(chosen)
    return {"rows": int(chosen.size), "unique_events": int(unique.size),
            "rows_beyond_first_per_event": int(chosen.size - unique.size),
            "unique_event_entry_values": int(np.unique(event_entry[unique]).size)}


def paired_selection(stage1, name):
    """Masks of the common truth-matched rows (nominal and design mass both valid) and their counts."""
    cols = stage1.columns
    entry = stage1.entry_of_row
    nominal_valid, nominal_invalid = classify_mass(cols["gg_mass"])
    design_valid, design_invalid = classify_mass(cols[f"gg_mass_calo_{name}"])
    matched = cols["gg_truth_matched"] == 1
    common = matched & nominal_valid & design_valid
    pop = lambda mask: population(entry, stage1.event_entry, mask)
    counts = {
        "all_rows": pop(np.ones_like(matched)),
        "truth_matched_rows": pop(matched),
        "nominal_invalid": {k: int(v.sum()) for k, v in nominal_invalid.items()},
        "design_invalid_all_rows": {k: int(v.sum()) for k, v in design_invalid.items()},
        "design_invalid_truth_matched": {k: int((matched & v).sum()) for k, v in design_invalid.items()},
        "truth_matched_design_invalid": pop(matched & ~design_valid),
        "common_truth_matched": pop(common),
        "events_with_truth_matched_row_but_no_common_row": int(
            np.setdiff1d(np.unique(entry[matched]), np.unique(entry[common])).size),
    }
    return common, counts


# --------------------------------------------------------------------------------------------------
# Binned response, closure blocks
# --------------------------------------------------------------------------------------------------

def quantile_edges(values, bins):
    edges = np.unique(np.quantile(np.asarray(values, dtype=float), np.linspace(0.0, 1.0, int(bins) + 1)))
    return edges


def _bin_masks(values, edges):
    for lo, hi in zip(edges[:-1], edges[1:]):
        yield lo, hi, (values >= lo) & ((values <= hi) if hi == edges[-1] else (values < hi))


def linearity_slope(energy, response, rel_sigma):
    """Weighted least squares response = a + b ln(E/10 GeV) with weights 1/sigma^2 (sigma = model resolution)."""
    x = np.log(np.asarray(energy, dtype=float) / 10.0)
    y = np.asarray(response, dtype=float)
    w = 1.0 / np.asarray(rel_sigma, dtype=float) ** 2
    sw = w.sum()
    xbar = float((w * x).sum() / sw)
    sxx = float((w * (x - xbar) ** 2).sum())
    slope = float((w * (x - xbar) * y).sum() / sxx)
    se = 1.0 / math.sqrt(sxx)
    return {"slope_per_e_fold": slope, "slope_se": se, "chi2_zero_slope": (slope / se) ** 2,
            "response_at_10gev": float((w * y).sum() / sw - slope * xbar),
            "response_at_10gev_se": float(math.sqrt(1.0 / sw + (xbar * se) ** 2)), "rows": int(x.size)}


def energy_response_bins(e_true, e_reco, model, edges):
    """Response E_reco/E_true - 1 in bins of E_true against the model resolution of the same rows."""
    stochastic, constant, electronics = energy_terms(model)
    e_true, e_reco = np.asarray(e_true, dtype=float), np.asarray(e_reco, dtype=float)
    ok = np.isfinite(e_true) & np.isfinite(e_reco) & (e_true > 0.0) & (e_reco > 0.0)
    e_true, e_reco = e_true[ok], e_reco[ok]
    response = e_reco / e_true - 1.0
    rel = energy_resolution(e_true, stochastic, constant, electronics)
    bins = []
    for lo, hi, mask in _bin_masks(e_true, edges):
        k = int(mask.sum())
        row = {"e_true_low_gev": float(lo), "e_true_high_gev": float(hi), "n": k, "limited": k < MIN_BIN_ROWS}
        if k >= 3:
            r = response[mask]
            std = float(np.std(r, ddof=1))
            predicted = float(np.sqrt(np.mean(rel[mask] ** 2)))
            row.update(mean_e_true_gev=float(e_true[mask].mean()), mean_response=float(r.mean()),
                       mean_response_se=std / math.sqrt(k), std=std,
                       sigma_iqr=float(np.subtract(*np.percentile(r, [75, 25])) / IQR_TO_SIGMA),
                       predicted_sigma=predicted, std_over_predicted=std / predicted,
                       std_over_predicted_se=std / predicted / math.sqrt(2.0 * (k - 1)))
        bins.append(row)
    summary = {"rows": int(e_true.size), "mean_response": float(response.mean()),
               "mean_response_se": float(response.std(ddof=1) / math.sqrt(e_true.size)),
               "std": float(response.std(ddof=1)),
               "predicted_rms_sigma": float(np.sqrt(np.mean(rel ** 2))),
               "tail_fraction_above_3_predicted_sigma": float(np.mean(response > 3.0 * rel)),
               "tail_fraction_below_minus_3_predicted_sigma": float(np.mean(response < -3.0 * rel)),
               "gaussian_one_sided_3sigma_fraction": 0.5 * math.erfc(3.0 / math.sqrt(2.0)),
               "linearity": linearity_slope(e_true, response, rel)}
    return {"bins": bins, "overall": summary}


def mass_response_bins(residual_mev, sigma_mev, key, edges):
    """Residual m_obs - m_true against the predicted mixture width in bins of ``key`` (pair energy)."""
    residual_mev, sigma_mev, key = (np.asarray(v, dtype=float) for v in (residual_mev, sigma_mev, key))
    bins = []
    for lo, hi, mask in _bin_masks(key, edges):
        k = int(mask.sum())
        row = {"key_low": float(lo), "key_high": float(hi), "n": k, "limited": k < MIN_BIN_ROWS}
        if k >= 5:
            r, s = residual_mev[mask], sigma_mev[mask]
            point = sample_statistics(r, np.ones((1, k)))
            predicted = mixture_half_width(s)
            row.update(mean_key=float(key[mask].mean()), mean_residual_mev=float(r.mean()),
                       mean_residual_mev_se=float(r.std(ddof=1) / math.sqrt(k)),
                       median_residual_mev=float(point["median"][0]),
                       half68_mev=float(point["half68"][0]), predicted_half68_mev=predicted,
                       half68_over_predicted=float(point["half68"][0] / predicted),
                       pull_rms=float(np.sqrt(np.mean((r / s) ** 2))),
                       mean_predicted_sigma_mev=float(s.mean()))
        bins.append(row)
    return bins


def width_closure(values_mev, pred, weights, center_is_truth):
    """Observed distribution of ``values_mev`` against the predicted mixture of N(0, sigma_i^2).

    With truth the values are residuals m_obs - m_true and pulls are meaningful; without truth they are
    the masses themselves and only the spread (about the median) is compared.
    """
    sigma_mev = 1e3 * pred["sigma"]
    observed = sample_statistics(values_mev, np.ones((1, values_mev.size)))
    boot = sample_statistics(values_mev, weights)
    predicted_half = mixture_half_width(sigma_mev, weights)
    predicted_half_point = mixture_half_width(sigma_mev)
    rms_boot, rms_point = weighted_rms(sigma_mev, weights), weighted_rms(sigma_mev, np.ones((1, sigma_mev.size)))
    variance = {k: float(np.sum(pred[k] ** 2)) for k in ("sigma_energy", "sigma_angle")}
    total = variance["sigma_energy"] + variance["sigma_angle"]
    ratio_half = boot["half68"] / predicted_half
    ratio_rms = boot["std"] / rms_boot
    out = {
        "n": int(values_mev.size),
        "observed_distribution": distribution(values_mev, weights),
        "predicted": {
            "half68_mev": predicted_half_point, "half68_mev_se": _se(predicted_half),
            "rms_mev": float(rms_point[0]), "rms_mev_se": _se(rms_boot),
            "mean_sigma_mev": float(np.mean(sigma_mev)), "median_sigma_mev": float(np.median(sigma_mev)),
            "energy_variance_fraction": variance["sigma_energy"] / total if total > 0.0 else None,
            "angle_variance_fraction": variance["sigma_angle"] / total if total > 0.0 else None,
            "linear_regime_fraction": float(np.mean(pred["linear_regime"])),
            "max_nonlinearity": float(np.max(pred["nonlinearity"])),
        },
        "observed_over_predicted": {
            "half68": float(observed["half68"][0] / predicted_half_point), "half68_se": _se(ratio_half),
            "std_over_rms": float(observed["std"][0] / rms_point[0]), "std_over_rms_se": _se(ratio_rms),
        },
        "center": "truth" if center_is_truth else "sample_median",
    }
    return out


def truth_closure(model, mass, rows, ctx):
    """Truth-kinematics closure of one mass column on ``rows`` (truth-available subset used)."""
    if ctx.truth is None:
        return None
    rows_t = rows[ctx.truth["available"][rows]]
    pred_all = predict(model, slice_kinematics(ctx.kin_truth, rows_t), ctx.convention)
    keep = pred_all["valid"]
    rows_t = rows_t[keep]
    if rows_t.size < 10:
        return {"status": "insufficient_rows", "n": int(rows_t.size)}
    pred = predict(model, slice_kinematics(ctx.kin_truth, rows_t), ctx.convention)
    weights = ctx.weights[:, rows_t]
    resid = 1e3 * (mass[rows_t] - ctx.truth["mass_pair"][rows_t])
    out = width_closure(resid, pred, weights, center_is_truth=True)
    out["rows_requested"] = int(rows.size)
    out["rows_without_usable_truth"] = int(rows.size - rows_t.size)
    out["pull"] = pull_statistics(resid / (1e3 * pred["sigma"]), weights)
    shift = second_order_mean_shift(pred["mass"], pred["sigma"], pred["s2h"], pred["c2h"], pred["sig1"],
                                    pred["sig2"])
    lin = pred["linear_regime"] & np.isfinite(shift)
    mass_true = ctx.truth["mass_pair"][rows_t]
    stats = sample_statistics(resid, np.ones((1, resid.size)))
    boot = sample_statistics(resid, weights)
    out["calibration"] = {
        "observed_mean_residual_mev": float(stats["mean"][0]), "observed_mean_residual_mev_se": _se(boot["mean"]),
        "observed_median_residual_mev": float(stats["median"][0]),
        "observed_median_residual_mev_se": _se(boot["median"]),
        "predicted_second_order_mean_shift_mev": float(1e3 * np.mean((shift * mass_true)[lin])),
        "second_order_rows": int(lin.sum()),
        "observed_mean_relative_residual": float(np.mean(resid / (1e3 * mass_true))),
        "note": ("second order in the photon fluctuations; below the statistical precision of one "
                 "1,000-event chunk for the broad designs"),
    }
    out["linearity_vs_pair_energy"] = {
        "variable": "true E1 + E2 [GeV]",
        "bins": mass_response_bins(resid, 1e3 * pred["sigma"], ctx.kin_truth["e1"][rows_t] + ctx.kin_truth["e2"][rows_t],
                                   ctx.mass_edges),
    }
    return out


def plug_in_closure(model, mass, rows, ctx):
    """Plug-in prediction at the nominal reconstructed kinematics against the spread of the measured mass."""
    pred = predict(model, slice_kinematics(ctx.kin_reco, rows), ctx.convention)
    keep = pred["valid"]
    rows = rows[keep]
    pred = predict(model, slice_kinematics(ctx.kin_reco, rows), ctx.convention)
    out = width_closure(1e3 * mass[rows], pred, ctx.weights[:, rows], center_is_truth=False)
    out["label"] = "plug-in at reconstructed kinematics against the measured mass spread; not a truth closure"
    return out


def stress_block(model, rows, ctx):
    """Hypothetical analytic rescalings of the same candidates (never regenerated)."""
    if ctx.truth is not None:
        rows = rows[ctx.truth["available"][rows]]
        kin = slice_kinematics(ctx.kin_truth, rows)
        basis, mass_scale = "truth_kinematics", ctx.truth["mass_pair"][rows]
    else:
        kin = slice_kinematics(ctx.kin_reco, rows)
        basis = "plug_in_reconstructed_kinematics"
        mass_scale = 2.0 * np.sqrt(kin["e1"] * kin["e2"] * kin["s2h"])
    base = predict(model, kin, ctx.convention)
    ok = base["valid"]
    base_half = 1e3 * mixture_half_width(base["sigma"][ok])
    out = {"hypothetical": True, "basis": basis, "baseline_half68_mev": base_half, "scenarios": {}}
    for name, spec in STRESS_SCENARIOS:
        entry = dict(spec)
        if "energy_scale" in spec:
            shift = 1e3 * float(np.median(mass_scale[ok])) * spec["energy_scale"]
            entry.update(mass_shift_mev=shift, mass_shift_over_baseline_half68=shift / base_half,
                         note=("a common fractional photon-energy scale k multiplies m by (1 + k) exactly: the "
                               "location shifts by k*m (median pair mass used), the relative width is "
                               "unchanged and the absolute width scales by the same factor (not tabulated)"))
        else:
            pred = predict(model, kin, ctx.convention, **spec)
            half = 1e3 * mixture_half_width(pred["sigma"][ok])
            entry.update(half68_mev=half, half68_over_baseline=half / base_half)
        out["scenarios"][name] = entry
    return out


# --------------------------------------------------------------------------------------------------
# Nominal Delphes direction response (truth required)
# --------------------------------------------------------------------------------------------------

def eta_phi(p):
    p = np.asarray(p, dtype=float)
    pt = np.hypot(p[:, 0], p[:, 1])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.arcsinh(p[:, 2] / pt), np.arctan2(p[:, 1], p[:, 0])


def direction_diagnostics(p_reco, p_true, vertex, pitch=0.02, phi_pitch=math.pi / 157.0):
    """Nominal reconstructed photon direction against the truth momentum and the truth ECAL impact."""
    eta_r, phi_r = eta_phi(p_reco)
    eta_t, phi_t = eta_phi(p_true)
    d_eta = eta_r - eta_t
    d_phi = (phi_r - phi_t + math.pi) % (2.0 * math.pi) - math.pi
    s = sin_theta(p_true)
    alpha = np.arccos(np.clip(np.sum(unit_vectors(p_reco) * unit_vectors(p_true), axis=1), -1.0, 1.0))
    impact = impact_direction(p_true, vertex)
    eta_i, phi_i = eta_phi(impact)
    pointing = np.arccos(np.clip(np.sum(impact * unit_vectors(p_true), axis=1), -1.0, 1.0))
    marginal = pitch / math.sqrt(TOWER_VARIANCE_DIVISOR["marginal"])
    centered = pitch / math.sqrt(TOWER_VARIANCE_DIVISOR["centered"])

    def rms(v):
        return float(np.sqrt(np.mean(v ** 2)))

    def same(a, b, step):
        return float(np.mean(np.floor(a / step) == np.floor(b / step)))

    return {
        "rows": int(d_eta.size),
        "rms_delta_eta": rms(d_eta), "rms_delta_phi": rms(d_phi),
        "expected_rms_marginal": marginal, "expected_rms_centered": centered,
        "rms_delta_eta_over_marginal": rms(d_eta) / marginal, "rms_delta_phi_over_marginal": rms(d_phi) / marginal,
        "max_abs_delta_eta": float(np.max(np.abs(d_eta))), "max_abs_delta_phi": float(np.max(np.abs(d_phi))),
        "tangent_component_rms_mrad": {
            "theta_direction": 1e3 * rms(s * d_eta), "phi_direction": 1e3 * rms(s * d_phi),
            "from_opening_angle": 1e3 * float(np.sqrt(np.mean(alpha ** 2) / 2.0)),
            "expected_marginal": 1e3 * rms(s * marginal), "expected_centered": 1e3 * rms(s * centered)},
        "tower_membership": {
            "eta_pitch": pitch, "phi_pitch": phi_pitch,
            "same_eta_tower_as_truth_momentum_direction": same(eta_r, eta_t, pitch),
            "same_eta_tower_as_truth_impact_point": same(eta_r, eta_i, pitch),
            "same_phi_tower_as_truth_impact_point": same(phi_r, phi_i, phi_pitch)},
        "truth_pointing_offset_mrad": {"rms": 1e3 * rms(pointing),
                                       "p95": 1e3 * float(np.percentile(pointing, 95))},
        "note": ("the nominal tower is chosen from the truth impact point seen from the origin and the "
                 "reconstructed position is uniform inside it; the pointing offset of the displaced B "
                 "vertex is not part of the analytic model"),
    }


# --------------------------------------------------------------------------------------------------
# Analysis driver
# --------------------------------------------------------------------------------------------------

def design_block(design, ctx):
    name = design["name"]
    stage1 = ctx.stage1
    common, counts = paired_selection(stage1, name)
    rows = np.nonzero(common)[0]
    mass = stage1.columns[f"gg_mass_calo_{name}"].astype(float)
    weights = ctx.weights[:, rows]
    block = {
        "parameters": dict(design), "direction_noise": direction_kind(design), "counts": counts,
    }
    n_merged = stage1.columns.get(f"gg_gamma_nmerged_calo_{name}")
    if n_merged is not None:
        block["counts"]["common_rows_with_merged_photons"] = int(np.sum(n_merged[rows] > 1))
    if rows.size < 20:
        block["status"] = "insufficient_common_rows"
        return block
    nominal_mev, design_mev = 1e3 * ctx.nominal[rows], 1e3 * mass[rows]
    nom_stats = sample_statistics(nominal_mev, weights)
    des_stats = sample_statistics(design_mev, weights)
    difference = design_mev - nominal_mev
    point_nom = sample_statistics(nominal_mev, np.ones((1, rows.size)))
    point_des = sample_statistics(design_mev, np.ones((1, rows.size)))
    corr = float(np.corrcoef(nominal_mev - np.median(nominal_mev), design_mev - np.median(design_mev))[0, 1])
    block["observed"] = {
        "nominal_on_common_rows_mev": distribution(nominal_mev, weights),
        "design_on_common_rows_mev": distribution(design_mev, weights),
        "design_over_nominal": {
            "half68": float(point_des["half68"][0] / point_nom["half68"][0]),
            "half68_se": _se(des_stats["half68"] / nom_stats["half68"]),
            "sigma_iqr": float(point_des["sigma_iqr"][0] / point_nom["sigma_iqr"][0]),
            "sigma_iqr_se": _se(des_stats["sigma_iqr"] / nom_stats["sigma_iqr"]),
            "median_difference_mev": float(point_des["median"][0] - point_nom["median"][0]),
            "median_difference_mev_se": _se(des_stats["median"] - nom_stats["median"])},
        "paired_difference_design_minus_nominal_mev": {
            **distribution(difference, weights),
            "expected_std_if_independent_mev": float(math.hypot(point_nom["std"][0], point_des["std"][0])),
            "centered_mass_correlation": corr},
        "fit_range_gev": list(FIT_RANGE),
        "rows_outside_fit_range": {
            "nominal": int(np.sum(~((ctx.nominal[rows] > FIT_RANGE[0]) & (ctx.nominal[rows] < FIT_RANGE[1])))),
            "design": int(np.sum(~((mass[rows] > FIT_RANGE[0]) & (mass[rows] < FIT_RANGE[1]))))},
    }
    block["truth_closure"] = {"design": truth_closure(design, mass, rows, ctx),
                              "nominal_on_same_rows": truth_closure(NOMINAL_DELPHES, ctx.nominal, rows, ctx)}
    block["plug_in_closure"] = {"design": plug_in_closure(design, mass, rows, ctx),
                                "nominal_on_same_rows": plug_in_closure(NOMINAL_DELPHES, ctx.nominal, rows, ctx)}
    energy = stage1.columns.get(f"gg_gamma_e_calo_{name}")
    if energy is not None and ctx.truth is not None:
        use = rows[ctx.truth["available"][rows] & (energy[rows] > 0.0)]
        block["energy_response_photon1"] = {
            "note": "gg_gamma_e_calo stores the emulated energy of photon 1 only",
            "e_true_edges_gev": [float(v) for v in ctx.energy_edges],
            **energy_response_bins(ctx.kin_truth["e1"][use], energy[use].astype(float), design, ctx.energy_edges)}
    block["stress"] = stress_block(design, rows, ctx)
    if ctx.fit_dscb:
        nominal_fit = fit_dscb(ctx.nominal[rows])
        design_fit = fit_dscb(mass[rows])
        block["dscb"] = {"fit_range_gev": list(FIT_RANGE), "rows": int(rows.size),
                         "nominal": nominal_fit, "design": design_fit,
                         "comparison": compare_dscb(nominal_fit, design_fit)}
    return block


def nominal_block(ctx):
    stage1 = ctx.stage1
    nominal_valid, _ = classify_mass(stage1.columns["gg_mass"])
    rows = np.nonzero(ctx.matched & nominal_valid)[0]
    block = {"model": dict(NOMINAL_DELPHES), "rows": population(stage1.entry_of_row, stage1.event_entry,
                                                                 ctx.matched & nominal_valid)}
    block["mass"] = {
        "distribution_mev": distribution(1e3 * ctx.nominal[rows], ctx.weights[:, rows]),
        "truth_closure": truth_closure(NOMINAL_DELPHES, ctx.nominal, rows, ctx),
        "plug_in_closure": plug_in_closure(NOMINAL_DELPHES, ctx.nominal, rows, ctx)}
    if ctx.truth is not None:
        use = rows[ctx.truth["available"][rows]]
        cols = stage1.columns
        block["energy_response"] = {
            "e_true_edges_gev": [float(v) for v in ctx.energy_edges],
            "photon1": energy_response_bins(ctx.kin_truth["e1"][use], cols["gg_photon1_energy"][use].astype(float),
                                            NOMINAL_DELPHES, ctx.energy_edges),
            "photon2": energy_response_bins(ctx.kin_truth["e2"][use], cols["gg_photon2_energy"][use].astype(float),
                                            NOMINAL_DELPHES, ctx.energy_edges)}
        block["direction_response"] = {
            "photon1": direction_diagnostics(
                np.stack([cols["gg_photon1_px"][use], cols["gg_photon1_py"][use], cols["gg_photon1_pz"][use]], 1).astype(float),
                ctx.truth["p1"][use], ctx.truth["vertex1"][use]),
            "photon2": direction_diagnostics(
                np.stack([cols["gg_photon2_px"][use], cols["gg_photon2_py"][use], cols["gg_photon2_pz"][use]], 1).astype(float),
                ctx.truth["p2"][use], ctx.truth["vertex2"][use])}
        masses = ctx.truth["parent_mass"][use]
        block["truth_pair_mass"] = {
            "parent_mass_gev_unique": [float(v) for v in np.unique(masses)],
            "max_abs_pair_minus_parent_mev": float(1e3 * np.max(np.abs(ctx.truth["mass_pair"][use] - masses))),
            "parent_abs_pdg_unique": [int(v) for v in np.unique(ctx.truth["parent_abs_pdg"][use])]}
    return block


def global_counts(stage1, matched, truth):
    entry = stage1.entry_of_row
    nominal_valid, nominal_invalid = classify_mass(stage1.columns["gg_mass"])
    counts = {
        "generated_events_processed": stage1.processed, "stage1_tree_entries": stage1.entries,
        "events_selected_counter": stage1.selected,
        "entries_without_candidate_rows": int(np.sum(stage1.rows_per_entry == 0)),
        "max_candidates_per_entry": int(stage1.rows_per_entry.max()) if stage1.rows_per_entry.size else 0,
        "unique_event_entry_values": int(np.unique(stage1.event_entry).size),
        "candidate_rows": int(entry.size),
        "truth_matched": population(entry, stage1.event_entry, matched),
        "not_truth_matched": population(entry, stage1.event_entry, ~matched),
        "nominal_invalid_rows": {k: int(v.sum()) for k, v in nominal_invalid.items()},
    }
    if stage1.input_entry is not None:
        counts["unique_input_entry_values"] = int(np.unique(stage1.input_entry).size)
    if truth is not None:
        counts["truth_kinematics_available"] = population(entry, stage1.event_entry, truth["available"])
    return counts


def analyse(stage1_path, stage0_path=None, design_table_path=None, reco_config_path=None,
            replicas=DEFAULT_REPLICAS, seed=DEFAULT_SEED, tower_convention="marginal", fit_dscb_shapes=True,
            energy_bins=6, mass_bins=4):
    stage1 = read_stage1(stage1_path)
    if stage1.processed > MAX_PROCESSED_EVENTS:
        raise ValueError(f"{stage1_path}: {stage1.processed} processed events exceed the "
                         f"{MAX_PROCESSED_EVENTS}-event pilot cap")
    table, table_match = resolve_design_table(stage1.design_names, design_table_path)
    designs = [d for d in table["designs"] if d["name"] in stage1.design_names]
    stage0 = read_stage0(stage0_path) if stage0_path else None
    identity, truth = validate_identity(stage1, stage0)
    if truth is not None and identity["checks"]["input_file_hash"]["matched_string"] is None \
            and stage1.input_file_hash is not None:
        identity["checks"]["input_file_hash"]["note"] = (
            "no known 'file/tree' string form reproduces the stored hash; identity rests on the exact "
            "4-vector and association checks")

    cols = stage1.columns
    nominal = cols["gg_mass"].astype(float)
    matched = cols["gg_truth_matched"] == 1
    weights = bootstrap_weights(stage1.entry_of_row, replicas, rng_seed(seed, "event_bootstrap"))
    p_reco = {k: np.stack([cols[f"gg_photon{k}_px"], cols[f"gg_photon{k}_py"], cols[f"gg_photon{k}_pz"]], 1)
              .astype(float) for k in (1, 2)}
    kin_reco = make_kinematics(p_reco[1], p_reco[2], cols["gg_photon1_energy"].astype(float),
                               cols["gg_photon2_energy"].astype(float))
    kin_truth = make_kinematics(truth["p1"], truth["p2"]) if truth is not None else None
    if truth is not None:
        pooled = np.concatenate([kin_truth["e1"][truth["available"]], kin_truth["e2"][truth["available"]]])
        pair = (kin_truth["e1"] + kin_truth["e2"])[truth["available"]]
    else:
        use = matched & (nominal > 0)
        pooled = np.concatenate([kin_reco["e1"][use], kin_reco["e2"][use]])
        pair = (kin_reco["e1"] + kin_reco["e2"])[use]
    ctx = SimpleNamespace(
        stage1=stage1, nominal=nominal, matched=matched, weights=weights, kin_reco=kin_reco, kin_truth=kin_truth,
        truth=truth, convention=tower_convention, fit_dscb=fit_dscb_shapes,
        energy_edges=quantile_edges(pooled, energy_bins), mass_edges=quantile_edges(pair, mass_bins))

    reco_record = reco_config_record(reco_config_path, table) if reco_config_path else None
    result = {
        "schema_version": 1,
        "name": "gg_detector_response_pilot",
        "status": "e3_pilot_not_frozen_not_a_likelihood_input",
        "purpose": ("Analytic photon-response propagation and same-chunk paired residual/linearity checks "
                    "of the nominal Delphes and truth-level emulated calorimeter designs on B0 -> gamma gamma."),
        "config_label": table["label"],
        "inputs": {
            "stage1": {**file_record(stage1_path), "tree": "events", "tree_entries": stage1.entries,
                       "eventsProcessed": stage1.processed, "eventsSelected": stage1.selected,
                       "has_input_entry": stage1.input_entry is not None,
                       "design_branches": stage1.design_names},
            "stage0": ({**file_record(stage0_path), "tree": "events", "tree_entries": stage0.entries}
                       if stage0 else None),
            "design_table": {k: table[k] for k in ("path", "resolved_path", "sha256", "size_bytes", "version",
                                                   "label")} | {"n_designs": len(table["designs"]),
                                                                "match": table_match},
            "reco_config": reco_record,
        },
        "parameters": {
            "seed": int(seed), "bootstrap_replicas": int(replicas),
            "bootstrap": "event-cluster multinomial weights; statistics of every quantity use the same replicas",
            "tower_convention": tower_convention,
            "tower_variance_divisor": TOWER_VARIANCE_DIVISOR[tower_convention],
            "tower_sigma_per_tangent_component_rad_at_sin_theta_1": {
                key: 0.02 / math.sqrt(div) for key, div in TOWER_VARIANCE_DIVISOR.items()},
            "fit_range_gev": list(FIT_RANGE), "dscb_fit": bool(fit_dscb_shapes),
            "energy_bin_edges_gev": [float(v) for v in ctx.energy_edges],
            "pair_energy_bin_edges_gev": [float(v) for v in ctx.mass_edges],
            "min_rows_per_unflagged_bin": MIN_BIN_ROWS, "linear_regime_limit": LINEAR_LIMIT,
            "max_processed_events": MAX_PROCESSED_EVENTS,
            "software": {"python": platform.python_version(), "numpy": np.__version__,
                         **{name: __import__(name).__version__ for name in ("scipy", "uproot", "awkward")}},
        },
        "identity": identity,
        "truth_kinematics": ("validated_exact_input_entry" if truth is not None
                             else "unavailable_plug_in_at_reconstructed_kinematics_only"),
        "counts": global_counts(stage1, matched, truth),
        "model": {
            "propagation": "sigma_m^2 = E1 E2 [sin^2(psi/2)(r1^2 + r2^2) + cos^2(psi/2)(s1^2 + s2^2)]",
            "second_order_mean_shift": "m * [ (1/2)(s1^2+s2^2) cos(psi)/(1-cos(psi)) - (1/2)(sigma_m/m)^2 ]",
            "nominal_delphes": {**NOMINAL_DELPHES, "source": "cards/card_IDEA.tcl ECalResolutionFormula, "
                                "EtaPhiRes 0.02, SmearTowerCenter true"},
            "nominal_equals_table_idea_delphes": any(
                energy_terms(d) == energy_terms(NOMINAL_DELPHES) and direction_kind(d) == "tower_uniform"
                and float(d.get("merge_size", 0.02)) == NOMINAL_DELPHES["merge_size"]
                for d in designs if d["name"] == "idea_delphes"),
        },
        "nominal": nominal_block(ctx),
        "designs": {d["name"]: design_block(d, ctx) for d in designs},
        "limitations": [
            "One Stage-1 chunk (<= 1,000 processed events); widths carry O(3 %) statistical errors and the "
            "DSCB tails are statistics-limited (limited fits are flagged, not hidden).",
            "Designs are truth-level emulations of the same Delphes production, not regenerated samples; "
            "no regenerated alternative is used or implied.",
            "Direct B0 -> gamma gamma photons only: one MC photon per cluster, so merging, shower-shape, "
            "seed, threshold and neighbouring-activity effects are not tested.",
            "Stress scenarios are hypothetical analytic rescalings of the same candidates.",
            "The analytic model is first order in independent photon fluctuations; the second-order mean "
            "shift is a diagnostic, and the displaced-vertex pointing offset is neglected (measured here).",
            "Plug-in predictions use reconstructed kinematics and are not a truth closure.",
            "Truth labels select the response sample only; nothing here enters a selection or a fit.",
        ],
    }
    return result


# --------------------------------------------------------------------------------------------------
# Strict JSON and CLI
# --------------------------------------------------------------------------------------------------

def to_jsonable(obj):
    """Python/NumPy objects to JSON types; non-finite floats become null (strict JSON has no NaN/inf)."""
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return to_jsonable(obj.tolist())
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        value = float(obj)
        return value if math.isfinite(value) else None
    return obj


def dumps_strict(obj):
    return json.dumps(to_jsonable(obj), indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def plot_summary(result, path):
    """Three-panel E3 summary: truth closure, pair-energy linearity and variance origin."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    designs = result["designs"]
    main = ("idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best")
    colors = {"idea_delphes": "#257de0", "idea_crystal": "#f47230", "cld": "#00b894",
              "allegro": "#f2a600", "grainita": "#ee7fac", "best": "#7b5ea7"}
    fig, axs = plt.subplots(1, 3, figsize=(16.0, 4.8))

    # (a) predicted versus observed central 68% half-width on the same truth-matched rows
    ax = axs[0]
    for name, block in designs.items():
        truth = block["truth_closure"]["design"]
        pred, obs = truth["predicted"], truth["observed_distribution"]
        x, y = pred["half68_mev"], obs["half68"]
        xerr, yerr = pred.get("half68_mev_se"), obs.get("half68_se")
        ax.errorbar(x, y, xerr=xerr, yerr=yerr, fmt="o", ms=4.5,
                    color=colors.get(name, "#8a8a8a"), alpha=0.95 if name in main else 0.55,
                    mec="white", mew=0.5, capsize=0, label=name if name in main else None)
        ax.annotate(name, (x, y), xytext=(3, 3), textcoords="offset points", fontsize=6.5,
                    color=colors.get(name, "#777777"), alpha=0.95 if name in main else 0.65)
    lim = ax.get_xlim() + ax.get_ylim()
    lo, hi = min(lim) * 0.85, max(lim) * 1.15
    ax.plot([lo, hi], [lo, hi], color="#777777", lw=1, ls="--", zorder=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("predicted $\\sigma_{68}(m_{\\gamma\\gamma})$ [MeV]")
    ax.set_ylabel("observed $\\sigma_{68}(m_{\\gamma\\gamma})$ [MeV]")
    ax.set_title("Truth closure on the same candidates", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="upper left")

    # (b) pair-energy linearity: mean residual with its standard error
    ax = axs[1]
    for name in main:
        if name not in designs:
            continue
        bins = designs[name]["truth_closure"]["design"]["linearity_vs_pair_energy"]["bins"]
        x = [b["mean_key"] for b in bins if not b["limited"]]
        y = [b["mean_residual_mev"] for b in bins if not b["limited"]]
        e = [b["mean_residual_mev_se"] for b in bins if not b["limited"]]
        ax.errorbar(x, y, yerr=e, fmt="o-", ms=4, lw=1, capsize=2,
                    color=colors.get(name, "#555555"), label=name)
    ax.axhline(0.0, color="#777777", lw=1, ls="--")
    ax.set_xlabel("true $E_1+E_2$ [GeV]")
    ax.set_ylabel("mean $m^{\\rm emu}-m^{\\rm nom}$ [MeV]")
    ax.set_title("Mass-response linearity (truth matched)", fontsize=10)
    ax.legend(fontsize=7, frameon=False)

    # (c) where the predicted width comes from, sorted by predicted half-width
    ax = axs[2]
    order = sorted(designs, key=lambda n: designs[n]["truth_closure"]["design"]["predicted"]["half68_mev"])
    x = np.arange(len(order))
    energy = np.array([designs[n]["truth_closure"]["design"]["predicted"]["energy_variance_fraction"] for n in order])
    angle = np.array([designs[n]["truth_closure"]["design"]["predicted"]["angle_variance_fraction"] for n in order])
    ax.bar(x, energy, color="#257de0", alpha=0.85, label="photon energy")
    ax.bar(x, angle, bottom=energy, color="#f2a600", alpha=0.85, label="opening angle")
    ax.set_xticks(x)
    ax.set_xticklabels(order, rotation=45, ha="right", fontsize=7)
    ax.set_ylim(0.0, 1.05)
    ax.set_ylabel("fraction of predicted mass variance")
    ax.set_title("Resolution origin (analytic propagation)", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="lower right")

    for ax in axs:
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    fig.suptitle("E3 pilot: one B$^0\\to\\gamma\\gamma$ chunk, truth-level emulation on the Delphes IDEA production",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print(f"wrote {path}", file=sys.stderr)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--stage1", default=DEFAULT_STAGE1,
                        help="Stage-1 chunk (default: v3 B0 chunk 0 on EOS)")
    parser.add_argument("--stage0", default=None,
                        help="matched Stage-0 EDM4hep file; default: the matched source when --stage1 is the "
                             "default, else none (plug-in only); 'none' disables truth kinematics")
    parser.add_argument("--design-table", default=None,
                        help="design table JSON; default: the repo table whose design names equal the file's")
    parser.add_argument("--reco-config", default=None, help="optional reco config recorded for provenance")
    parser.add_argument("--out", default=None, help="write the JSON here (default: stdout)")
    parser.add_argument("--fig", default=None, help="optional E3 summary figure (PNG)")
    parser.add_argument("--replicas", type=int, default=DEFAULT_REPLICAS, help="bootstrap replicas (>= 2)")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--tower-convention", choices=sorted(TOWER_VARIANCE_DIVISOR), default="marginal")
    parser.add_argument("--skip-dscb", action="store_true", help="skip the DSCB fits (quick check)")
    parser.add_argument("--energy-bins", type=int, default=6)
    parser.add_argument("--pair-energy-bins", type=int, default=4)
    args = parser.parse_args(argv)
    if args.replicas < 2:
        parser.error("--replicas must be at least 2")
    if args.stage0 is None and args.stage1 == DEFAULT_STAGE1:
        args.stage0 = DEFAULT_STAGE0
    if args.stage0 is not None and args.stage0.lower() == "none":
        args.stage0 = None
    return args


def main(argv=None):
    args = parse_args(argv)
    result = analyse(args.stage1, args.stage0, args.design_table, args.reco_config, args.replicas, args.seed,
                     args.tower_convention, not args.skip_dscb, args.energy_bins, args.pair_energy_bins)
    if args.fig:
        result["figure"] = str(args.fig)
    text = dumps_strict(result)
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text)
        print(f"wrote {out}", file=sys.stderr)
    else:
        sys.stdout.write(text)
    if args.fig:
        plot_summary(result, args.fig)
    return 0


if __name__ == "__main__":
    sys.exit(main())
