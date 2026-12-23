#!/usr/bin/env python3
"""Absolute massless rate for B+ -> l+ nu gamma from arXiv:1804.04962.

Source
------
M. Beneke, V. M. Braun, Yao Ji, Yan-Bing Wei,
"Radiative leptonic decay B -> gamma l nu_l with subleading power corrections",
arXiv:1804.04962v1 [hep-ph] (JHEP 07 (2018) 154) -- cited below as B18.

Equation numbers are B18's unless marked BR11, which is
M. Beneke and J. Rohrwild, arXiv:1110.3228 (EPJC 71 (2011) 1818).

Conventions
-----------
* Massless lepton limit, m_l = 0.  The same prediction therefore applies to
  l = e and l = mu; no massive-lepton (m_l/E_gamma) reinterpretation is done
  anywhere in this module.  Restricting to m_l = 0 is exactly the validity
  domain B18 states below Eq. (2.1).
* Photon energy E_gamma and lepton energy E_l are in the B rest frame.  The
  energy fractions are x_i = 2 E_i / m_B with x_gamma + x_l + x_nu = 2, so
  every x_i lies in [0, 1] and the physical region is the triangle
        E_gamma <= m_B/2,  E_l <= m_B/2,  E_nu = m_B - E_gamma - E_l <= m_B/2.
* Form factors: B18 Eq. (2.7) defines F_V and F_A *without* the lepton-emission
  contact term and writes the rate (B18 Eq. 2.6) as
        |F_V|^2 + |F_A + e_l f_B/E_gamma|^2 .
  BR11 Eq. (2.10) instead folds the contact term into the axial form factor,
        F_A(folded) = F_A + e_l f_B/E_gamma ,
  and the difference is then the published model-independent identity
  (BR11 Eq. 2.14)
        F_A(folded) - F_V = (f_B/E_gamma)
              [ e_l - e_b m_B/m_b - e_u m_B/(2 E_gamma) ] .
  This module always uses the *folded* axial form factor and returns it as
  ``F_A``; ``axial_contact_term`` is the contact piece alone.  Charge
  assignment, following B18: e_u = +2/3, e_b = -1/3, e_l = -1 for the charged
  lepton of the b-decay convention (B^- -> gamma l^- nubar).  The CP
  conjugate B^+ -> gamma l^+ nu has the *same* (E_gamma, E_l) density: by CP
  invariance the l^+ and l^- energy spectra coincide, so the charge factors
  must NOT be flipped when analysing the B^+ sample.  There is deliberately
  no channel switch in this module: flipping e_l would be a physics error of
  order the contact term.
* The overall normalisation uses alpha_em at the scale of the process; B18
  and BR11 quote alpha_em = 1/129 (BR11 Table 1) while B18 Table 1 does not
  state a value.  ``Inputs`` defaults to 1/137.036 (a 7% normalisation
  difference, far below the missing soft-correction uncertainty recorded
  below) and ``PAPER_INPUTS`` uses 1/129 so published comparisons are
  apples-to-apples.

Implemented
-----------
1. Exact massless three-body kinematics: physical-region mask, Dalitz edges,
   lepton energy at fixed photon energy, dilepton invariant masses, and the
   lepton helicity angle in the l-nu rest frame (Sec. "Kinematics").
2. Absolute double-differential (Dalitz) rate, B18/BR11 Eq. (2.12):
       d^2Gamma/(dE_g dE_l) = alpha G_F^2 |V_ub|^2/(16 pi^2) m_B^3 (1-x_g)
           [ (1-x_nu)^2 (F_A+F_V)^2 + (1-x_l)^2 (F_A-F_V)^2 ],
   and its exact integral over E_l, the single-differential rate
       dGamma/dE_g = alpha G_F^2 |V_ub|^2/(48 pi^2) m_B^4 (1-x_g) x_g^3
           (F_A^2 + F_V^2),
   which equals B18 Eq. (2.6).  Also provided per energy-fraction
   (d^2Gamma/dx_g dx_l) for generator-level comparisons.
3. Leading-power (LP) form factor at tree level, B18 Eq. (2.7) with R = 1:
       F_V = F_A = e_u f_B m_B / (2 E_gamma lambda_B).
4. The exact analytic symmetry-breaking power correction, B18 Eq. (2.9):
       dxi(E_gamma) = e_b f_B m_B/(2 E_gamma m_b) + e_u f_B m_B/(2 E_gamma)^2 ,
   entering as F_V = LP + xi + dxi, F_A = LP + xi - dxi + e_l f_B/E_gamma.
   This piece is independent of lambda_B and of the LCDA model, and is
   verified against the published curve of B18 Fig. 4.
5. Optionally (``radiative="nll"``) the NLL-resummed hard factor
   R = C K^-1 U J of BR11 Eqs. (2.16)-(2.24) and App. A, i.e. the *leading
   power* piece of B18's prediction.  Verified against BR11's quoted
   alpha_s(1.5 GeV) = 0.348929 for Lambda_MS^(4) = 0.291552 GeV, the quoted
   20-25% reduction of the amplitude, and the residual scale stability.
   ``radiative="none"`` (default) is the transparent tree-level LP.
6. The hard-collinear, symmetry-preserving piece xi_ht(E_gamma), B18
   Eqs. (3.5) + (3.9), as the explicit opt-in switch ``xi_ht``:
       xi_ht = -(e_u f_B m_B)/(2 E^2) [ 2(lE^2+2 lH^2)/D + 1/2 ]
               + (e_u f_B m_B)/(4 m_b E) [ Lambda_bar/lambda_B - 2
                                           + 4(lE^2-lH^2)/D ],
   D = 6 Lambda_bar^2 + 2 lE^2 + lH^2, Lambda_bar = m_B - m_b, with
   HigherTwist(lambda_E2=0.11, lambda_H2=0.18) GeV^2 as the default
   (B18 Eq. A.27 sum-rule values).  This is the B18 Eq. (5.7) closed form of
   the LCDA integrals in Eqs. (3.5)/(3.9); both algebraic routes are
   implemented (``xi_hard_collinear``, ``xi_hard_collinear_closed``) and their
   equality is tested.  It is NOT the full xi.
7. Partial and total widths/branching fractions with a photon-energy cut
   (default E_gamma* > 1 GeV), plus the closed-form LP total
       Gamma_LP = alpha G_F^2 |V_ub|^2 e_u^2 f_B^2 m_B^5/(288 pi^2 lambda_B^2)
   and LP partial fraction 1 - 3 x_c^2 + 2 x_c^3 (x_c = 2 E_min/m_B), used as
   exact checks.

Not implemented (deliberately, and not faked)
---------------------------------------------
* The "symmetry-preserving" power correction xi(E_gamma) of B18 Eq. (5.1),
       xi = xi_hard-collinear(1/E_gamma, 1/m_b) + xi_soft(NLO)
            + xi_soft(tw-3,4) + xi_soft(tw-5,6),
  needs the B-meson LCDA model, its LL evolution from mu_0 to mu, the Borel
  and continuum parameters s_0, M^2, the higher-twist matrix elements
  lambda_E^2, lambda_H^2 and the quark condensate.  It is exposed as an
  explicit argument ``xi`` (default 0) rather than approximated.  Its size is
  the dominant theory uncertainty: B18 Fig. 3 shows the normalised LO soft
  piece xihat_soft(2 GeV)/(2 E_gamma) reaching order -1.0 GeV/(2*2 GeV) ~
  -25%, i.e. a factor-level change of the rate; B18's own numbers (F_V(2 GeV)
  = 0.258 and 0.435 at lambda_B = 0.35 GeV) are reproduced by this module only
  to the extent that the omitted xi is small, and ``benchmarks()`` reports the
  exact ratio instead of claiming a reproduction.
* The soft pieces xi_soft(NLO), xi_soft(tw-3,4) and xi_soft(tw-5,6): they need
  the LL-evolved LCDA and the Borel/continuum treatment.  The
  *symmetry-breaking* part dxi is implemented (item 4) and the hard-collinear
  piece xi_ht is implemented (item 7); only the three soft pieces are missing.
* Massive-lepton terms; non-zero photon virtuality; QED corrections to the
  power-suppressed terms (B18/BR11 state they are not included either).

Scheme record
-------------
* lambda_B is the first inverse moment at the scale stored in ``Inputs.mu0``
  (default 1 GeV).  The LP prefactor uses ``Inputs.lambda_B`` directly unless
  ``evolve_lambda_b=True``, which applies the first-order BR11 Eq. (2.28)
  relation; that is a recorded scheme choice, not the LL-evolved value B18
  uses for its soft corrections.
* R is evaluated at mu_h1 = mu_h2 = m_b (BR11's default), with sigma_1,
  sigma_2 in BR11's ln(mu_0/omega) convention (NOT B18's
  ln(lambda_B e^-gamma_E/omega) convention, Eq. (5.2) of B18).  The two
  conventions differ and must not be mixed.
* The hard coefficient C(E_gamma, mu) of BR11 Eq. (2.17) is singular at
  E_gamma = m_b/2 (removable limit implemented) and is used beyond
  E_gamma = m_b/2 only as the analytic continuation the published figures
  also use; E_gamma ~ m_B/2 is outside the region where the E_gamma ~ m_b
  expansion is controlled.
* B18 states the power expansion is not reliable below E_gamma ~ 1.5 GeV and
  that their E_gamma > 1 GeV curves are "at best indicative".  A 1 GeV cut is
  a study convention here, not a theory-controlled prediction.
* End-point behaviour: because dxi ~ 1/E_gamma^2 and e_l f_B/E_gamma enters
  F_A, the truncated rate behaves as dGamma/dE_gamma ~ 1/E_gamma for
  E_gamma -> 0 (the dxi^2 and dxi*LP terms), so the TOTAL rate including power
  corrections is logarithmically divergent and NOT defined.  Only partial
  rates with E_min > 0 are meaningful; ``partial_width``/``total_branching``
  raise for ``power_corrections=True`` with e_min = 0.  The pure leading-power
  total is finite and is provided analytically.

Quantitative status (paper inputs, lambda_B = 0.35 GeV)
------------------------------------------------------
* BR(E_gamma > 1 GeV) = 4.70e-6 (tree LP, exact closed form),
  3.96e-6 (+ dxi and contact), 2.74e-6 (+ NLL R), 2.09e-6 (+ xi_ht),
  1.24e-6 (+ NLL and xi_ht).
* F_V(2 GeV) = 0.337 (sigma-hat_1 = +0.693) and 0.326 (-0.693), versus the
  published full-chain 0.258 and 0.435: the missing spread and level are the
  soft xi, which in B18 Fig. 3 is strongly sigma_1 dependent.  These are
  quoted gaps, not reproductions.
* The symmetry-breaking dxi is reproduced exactly: the max difference from
  the digitised B18 Fig. 4 curve is 7.3e-6 over 1.5-2.6 GeV.

Usage
-----
    from theory import Inputs, dalitz_density_e, partial_branching
    inputs = Inputs()                       # study defaults
    br = partial_branching(1.0, inputs=inputs)
    python3 studies/bplus_lnugamma/theory.py --json   # benchmark table
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import quad
from scipy.special import spence

# --------------------------------------------------------------------------
# constants
# --------------------------------------------------------------------------

HBAR_GEV_S = 6.582119569e-25          # GeV s
ZETA3 = 1.2020569031595942
CF = 4.0 / 3.0

# QCD beta function and anomalous dimensions, n_f = 4 (BR11 App. A).
NF = 4
BETA0 = 11.0 - 2.0 * NF / 3.0
BETA1 = 102.0 - 38.0 * NF / 3.0
BETA2 = 2857.0 / 2.0 - 5033.0 * NF / 18.0 + 325.0 * NF**2 / 54.0
GAMMA_CUSP0 = 4.0 * CF
GAMMA_CUSP1 = CF * (268.0 / 3.0 - 4.0 * math.pi**2 - 40.0 / 9.0 * NF)
GAMMA_CUSP2 = CF * (
    1470.0
    - 536.0 * math.pi**2 / 3.0
    + 44.0 * math.pi**4 / 5.0
    + 264.0 * ZETA3
    + NF * (-1276.0 / 9.0 + 80.0 * math.pi**2 / 9.0 - 208.0 / 3.0 * ZETA3)
    - 16.0 / 27.0 * NF**2
)
# SCET heavy-light current anomalous dimension (BR11 App. A).
GAMMA_HL0 = -5.0 * CF
GAMMA_HL1 = CF * (
    -1585.0 / 18.0 - 5.0 * math.pi**2 / 6.0 + 34.0 * ZETA3
    + NF * (125.0 / 27.0 + math.pi**2 / 3.0)
)
# HQET heavy-light current anomalous dimension (BR11 App. A).
GAMMA_HQET0 = -3.0 * CF
GAMMA_HQET1 = CF * (-127.0 / 6.0 - 14.0 * math.pi**2 / 9.0 + 5.0 / 3.0 * NF)


@dataclass(frozen=True)
class Inputs:
    """Numerical inputs.  Units: GeV, GeV^-2, s.

    Defaults are the study defaults: PDG 2026 charged-B mass and lifetime,
    FLAG f_B, the exclusive |V_ub| average and lambda_B = 350 MeV, i.e. the
    parameters B18 calls central, with PDG-rounded values.  ``PAPER_INPUTS``
    reproduces B18 Table 1 exactly for published comparisons.
    """

    m_B: float = 5.27934       # GeV, PDG charged B
    m_b: float = 4.80          # GeV, pole mass, B18 Table 1 central
    m_rho: float = 0.77526     # GeV, B18 Table 1 (only used by soft pieces)
    f_B: float = 0.190         # GeV, decay constant at mu_0
    lambda_B: float = 0.350    # GeV, first inverse moment at mu_0
    mu0: float = 1.0           # GeV, reference scale of f_B, lambda_B, sigma_n
    mu: float = 1.5            # GeV, default hard-collinear scale
    mu_h: float = 4.80         # GeV, default hard scale (BR11: mu_h1=mu_h2=m_b)
    alpha_em: float = 1.0 / 137.035999084
    G_F: float = 1.1663787e-5  # GeV^-2
    V_ub: float = 3.70e-3      # exclusive average, B18 Table 1
    tau_B: float = 1.638e-12   # s, B18 Table 1
    e_u: float = 2.0 / 3.0
    e_b: float = -1.0 / 3.0
    e_l: float = -1.0          # charged lepton of the b-decay convention
    sigma1: float = 1.5        # BR11 convention ln(mu0/omega); only in R
    sigma2: float = 3.0
    evolve_lambda_b: bool = False  # use lambda_B(mu) in the LP prefactor (BR11)
    lambda_qcd: float = 0.291552  # GeV, Lambda_MS^(4), B18 Table 1


PAPER_INPUTS = Inputs(
    m_B=5.27929,
    f_B=0.192,
    alpha_em=1.0 / 129.0,
    V_ub=3.70e-3,
    tau_B=1.638e-12,
)

# --------------------------------------------------------------------------
# kinematics
# --------------------------------------------------------------------------


def x_gamma(e_gamma, inputs: Inputs):
    """x_gamma = 2 E_gamma / m_B."""
    return 2.0 * np.asarray(e_gamma, dtype=float) / inputs.m_B


def x_lepton(e_lepton, inputs: Inputs):
    """x_l = 2 E_l / m_B."""
    return 2.0 * np.asarray(e_lepton, dtype=float) / inputs.m_B


def x_neutrino(e_gamma, e_lepton, inputs: Inputs):
    """x_nu = 2 - x_gamma - x_l, from energy conservation."""
    return 2.0 - x_gamma(e_gamma, inputs) - x_lepton(e_lepton, inputs)


def q2(e_gamma, inputs: Inputs):
    """Lepton-pair invariant mass squared, B18 Eq. (2.4) with p^2 = 0."""
    e_gamma = np.asarray(e_gamma, dtype=float)
    return inputs.m_B**2 - 2.0 * inputs.m_B * e_gamma


def m2_lepton_gamma(e_gamma, e_lepton, inputs: Inputs):
    """(p_l + p_gamma)^2 = m_B^2 - 2 m_B E_nu (massless three-body)."""
    return inputs.m_B**2 - 2.0 * inputs.m_B * (
        inputs.m_B - np.asarray(e_gamma, dtype=float)
        - np.asarray(e_lepton, dtype=float))


def m2_lepton_neutrino(e_gamma, inputs: Inputs):
    """(p_l + p_nu)^2 = q^2."""
    return q2(e_gamma, inputs)


def lepton_energy_bounds(e_gamma, inputs: Inputs):
    """Physical E_l range at fixed E_gamma, [m_B/2 - E_gamma, m_B/2].

    Equivalently x_l in [1 - x_gamma, 1].  Returns two arrays shaped like
    ``e_gamma`` so callers can broadcast.
    """
    e_gamma = np.asarray(e_gamma, dtype=float)
    return (0.5 * inputs.m_B - e_gamma,
            np.full_like(e_gamma, 0.5 * inputs.m_B))


def phase_space_mask(e_gamma, e_lepton, inputs: Inputs, tol=1e-12):
    """True where (E_gamma, E_l) is inside the massless three-body region.

    Equivalent to 0 <= x_i <= 1 for i = gamma, l, nu, which for x_gamma + x_l
    + x_nu = 2 is the full Dalitz triangle.  ``tol`` is relative to m_B.
    """
    eg = np.asarray(e_gamma, dtype=float)
    el = np.asarray(e_lepton, dtype=float)
    half = 0.5 * inputs.m_B
    eps = tol * inputs.m_B
    enu = inputs.m_B - eg - el
    return (
        (eg >= -eps) & (el >= -eps) & (enu >= -eps)
        & (eg <= half + eps) & (el <= half + eps) & (enu <= half + eps)
    )


def cos_theta_lepton(e_gamma, e_lepton, inputs: Inputs):
    """cos of the lepton helicity angle in the l-nu rest frame.

    E_l = (m_B - E_gamma)/2 + (E_gamma/2) cos(theta), hence
    cos(theta) = (2 E_l - m_B + E_gamma)/E_gamma.  cos(theta) = +1 is the
    configuration in which the lepton recoils against the photon, i.e.
    maximal E_l.
    """
    eg = np.asarray(e_gamma, dtype=float)
    el = np.asarray(e_lepton, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (2.0 * el - inputs.m_B + eg) / eg


def lepton_energy_from_cos(e_gamma, cos_theta, inputs: Inputs):
    """Inverse of cos_theta_lepton."""
    eg = np.asarray(e_gamma, dtype=float)
    return 0.5 * (inputs.m_B - eg + eg * np.asarray(cos_theta, dtype=float))


# --------------------------------------------------------------------------
# form factors
# --------------------------------------------------------------------------


def leading_power_form_factor(e_gamma, inputs: Inputs, radiative="none"):
    """LP form factor, B18 Eq. (2.7) with the radiative factor R.

    F_V = F_A = e_u f_B m_B / (2 E_gamma lambda_B) * R.
    ``inputs.evolve_lambda_b`` switches lambda_B to lambda_B(mu) with mu =
    ``inputs.mu`` through the first-order BR11 Eq. (2.28) relation; the
    default keeps the published input value at mu_0 so the tree-level LP is
    transparent.
    """
    eg = np.asarray(e_gamma, dtype=float)
    lam = (lambda_b_at_mu(inputs) if inputs.evolve_lambda_b
           else inputs.lambda_B)
    base = inputs.e_u * inputs.f_B * inputs.m_B / (2.0 * eg * lam)
    if radiative == "none":
        return base
    if radiative == "nll":
        return base * radiative_factor(eg, inputs)
    raise ValueError(f"unknown radiative option {radiative!r}")


def delta_xi(e_gamma, inputs: Inputs):
    """Symmetry-breaking power correction dxi, B18 Eq. (2.9) (exact input).

    dxi = e_b f_B m_B/(2 E_gamma m_b) + e_u f_B m_B/(2 E_gamma)^2.
    Enters as F_V = ... + dxi and F_A = ... - dxi.  The lambda_B- and
    model-independent benchmark used by B18 Fig. 4.
    """
    eg = np.asarray(e_gamma, dtype=float)
    return (
        inputs.e_b * inputs.f_B * inputs.m_B / (2.0 * eg * inputs.m_b)
        + inputs.e_u * inputs.f_B * inputs.m_B / (2.0 * eg) ** 2
    )


def axial_contact_term(e_gamma, inputs: Inputs):
    """Lepton-emission contact contribution e_l f_B / E_gamma (folded into F_A)."""
    return inputs.e_l * inputs.f_B / np.asarray(e_gamma, dtype=float)


def form_factors(e_gamma, inputs: Inputs, xi=0.0, radiative="none",
                 power_corrections=True, xi_ht=False):
    """Return (F_V, F_A) with F_A *including* the lepton contact term.

    F_V = LP + xi + dxi
    F_A = LP + xi - dxi + e_l f_B/E_gamma
    so that the rate is |F_V|^2 + |F_A|^2 (B18 Eq. 2.6 / BR11 Eq. 2.10).

    ``xi`` is an additive symmetry-preserving power correction; it defaults to
    0 because this module implements only its hard-collinear part.  ``xi_ht``
    is the named model switch for that part: pass ``True`` for the default
    Braun-2017 higher-twist parameters (``HigherTwist``) or a ``HigherTwist``
    instance for a scan; ``xi_ht=False`` (default) leaves it out.  The soft
    parts of xi are NOT implemented.  ``power_corrections=False`` drops both
    dxi and the contact term, leaving the pure leading power (times R if
    requested), which is the mode used for the closed-form checks.
    """
    lp = leading_power_form_factor(e_gamma, inputs, radiative=radiative)
    if not power_corrections:
        return lp, lp + 0.0 * lp
    dxi = delta_xi(e_gamma, inputs)
    xi_ht_val = _xi_ht_value(e_gamma, inputs, xi_ht)
    fv = lp + xi + xi_ht_val + dxi
    fa = lp + xi + xi_ht_val - dxi + axial_contact_term(e_gamma, inputs)
    return fv, fa


def axial_minus_vector(e_gamma, inputs: Inputs, xi=0.0):
    """F_A - F_V.  With xi cancelling this is the published BR11 Eq. (2.14)."""
    dxi = delta_xi(e_gamma, inputs)
    return -2.0 * dxi + axial_contact_term(e_gamma, inputs)


# --------------------------------------------------------------------------
# NLL radiative factor of the leading-power term (BR11)
# --------------------------------------------------------------------------


def alpha_s_3loop(mu, lambda_qcd=None, nf=NF):
    """Three-loop MS-bar alpha_s, BR11 Eq. (A.14), n_f = 4 by default."""
    if lambda_qcd is None:
        lambda_qcd = Inputs.lambda_qcd
    if nf != NF:
        raise ValueError("beta coefficients in this module are for n_f = 4")
    mu = np.asarray(mu, dtype=float)
    log = np.log(mu**2 / lambda_qcd**2)
    return 4.0 * math.pi / (BETA0 * log) * (
        1.0
        - BETA1 / BETA0**2 * np.log(log) / log
        + BETA1**2 / BETA0**4 / log**2
        * ((np.log(log) - 0.5) ** 2 + BETA2 * BETA0 / BETA1**2 - 1.25)
    )


def _real_dilog(x):
    """Real Li_2(x) for x <= 1 (real branch; x < 0 uses the reflection)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    lo = x <= 0.0
    hi = ~lo
    out[hi] = spence(x[hi])
    y = x[lo]
    out[lo] = -spence(y / (y - 1.0)) - 0.5 * np.log1p(-y) ** 2
    return out


def _u1(e_gamma, mu_h, mu, a_mu, a_muh):
    """SCET current evolution factor U_1, BR11 Eq. (A.3), NLL expansion.

    Vectorised in ``e_gamma``; the remaining arguments are scalars.
    """
    r = a_mu / a_muh
    lr = math.log(r)
    ln_e = np.log(2.0 * np.asarray(e_gamma, dtype=float) / mu_h)
    expo = -GAMMA_CUSP0 / (4.0 * BETA0**2) * (
        4.0 * math.pi / a_muh * (lr - 1.0 + 1.0 / r)
        - BETA1 / (2.0 * BETA0) * lr**2
        + (GAMMA_CUSP1 / GAMMA_CUSP0 - BETA1 / BETA0) * (r - 1.0 - lr)
    )
    pref = (2.0 * np.asarray(e_gamma, dtype=float) / mu_h) ** (
        -GAMMA_CUSP0 / (2.0 * BETA0) * lr) * (
        r ** (-GAMMA_HL0 / (2.0 * BETA0)))
    bracket = (
        1.0
        - a_muh / (4.0 * math.pi) * GAMMA_CUSP0 / (4.0 * BETA0**2) * (
            GAMMA_CUSP2 / (2.0 * GAMMA_CUSP0) * (1.0 - r) ** 2
            + BETA2 / (2.0 * BETA0) * (1.0 - r**2 + 2.0 * lr)
            - GAMMA_CUSP1 * BETA1 / (2.0 * GAMMA_CUSP0 * BETA0)
            * (3.0 - 4.0 * r + r**2 + 2.0 * r * lr)
            + BETA1**2 / (2.0 * BETA0**2) * (1.0 - r) * (1.0 - r - 2.0 * lr)
        )
        + a_muh / (4.0 * math.pi) * (
            ln_e * (GAMMA_CUSP1 / (2.0 * BETA0)
                    - GAMMA_CUSP0 * BETA1 / (2.0 * BETA0**2))
            + GAMMA_HL1 / (2.0 * BETA0)
            - GAMMA_HL0 * BETA1 / (2.0 * BETA0**2)
        ) * (1.0 - r)
    )
    return np.exp(expo) * pref * bracket


def _u2(mu_h, mu, a_mu, a_muh):
    """HQET decay-constant evolution U_2, BR11 App. A (cusp set to zero)."""
    r = a_mu / a_muh
    return r ** (-GAMMA_HQET0 / (2.0 * BETA0)) * (
        1.0
        + a_muh / (4.0 * math.pi)
        * (GAMMA_HQET1 / (2.0 * BETA0)
           - GAMMA_HQET0 * BETA1 / (2.0 * BETA0**2)) * (1.0 - r)
    )


def _hard_coefficient(e_gamma, mu, m_b, a_mu):
    """One-loop hard matching C, BR11 Eq. (2.17).  Vectorised in e_gamma."""
    eg = np.asarray(e_gamma, dtype=float)
    x = 2.0 * eg / m_b
    log_e = np.log(2.0 * eg / mu)
    # (3-2x) ln(x)/(1-x) -> -1 as x -> 1; avoid the removable 0/0.
    near = np.abs(x - 1.0) < 1e-9
    safe = np.where(near, 1.0, 1.0 - x)
    ratio = (3.0 - 2.0 * x) * np.log(np.where(near, 1.0, x)) / safe
    ratio = np.where(near, -1.0, ratio)
    return 1.0 + a_mu * CF / (4.0 * math.pi) * (
        -2.0 * log_e**2 + 5.0 * log_e - ratio
        - 2.0 * _real_dilog(1.0 - x) - 6.0 - math.pi**2 / 12.0)


def _jet_factor(e_gamma, mu, sigma1, sigma2, a_mu, mu0=1.0):
    """Hard-collinear factor J, BR11 Eq. (2.20).  Vectorised in e_gamma."""
    log = np.log(2.0 * np.asarray(e_gamma, dtype=float) * mu0 / mu**2)
    return 1.0 + a_mu * CF / (4.0 * math.pi) * (
        log**2 - 2.0 * sigma1 * log - 1.0 - math.pi**2 / 6.0 + sigma2)


def _decay_constant_matching(mu, m_b, a_mu):
    """HQET -> QCD decay-constant matching K, BR11 Eq. (2.21)."""
    return 1.0 + a_mu * CF / (4.0 * math.pi) * (
        1.5 * math.log(m_b**2 / mu**2) - 2.0)


def radiative_factor(e_gamma, inputs: Inputs, mu=None, mu_h=None,
                     alpha_s_mu=None, alpha_s_muh=None):
    """NLL radiative factor R = C K^-1 U J for the LP form factor.

    Coefficients from BR11 Eqs. (2.16)-(2.24) and App. A, evaluated at
    mu_h1 = mu_h2 = mu_h (default m_b) and the hard-collinear scale mu.
    Broadcasting: ``e_gamma`` may be a scalar or an array.  Passing
    alpha_s_mu = alpha_s_muh = 0 returns exactly 1, which is the tree-level
    check used in the tests.
    """
    mu = inputs.mu if mu is None else mu
    mu_h = inputs.mu_h if mu_h is None else mu_h
    eg = np.asarray(e_gamma, dtype=float)
    if np.any(eg <= 0.0):
        raise ValueError("radiative_factor needs E_gamma > 0 (the NLL hard "
                         "coefficient is not defined at E_gamma = 0)")
    a_mu = (float(alpha_s_3loop(mu, inputs.lambda_qcd))
            if alpha_s_mu is None else float(alpha_s_mu))
    a_muh = (float(alpha_s_3loop(mu_h, inputs.lambda_qcd))
             if alpha_s_muh is None else float(alpha_s_muh))
    if a_mu == 0.0 and a_muh == 0.0:
        # Zero-coupling limit: every factor is 1 by construction.
        return np.ones_like(eg)
    c = _hard_coefficient(eg, mu_h, inputs.m_b, a_muh)
    k_inv = 1.0 / _decay_constant_matching(mu_h, inputs.m_b, a_muh)
    u = _u1(eg, mu_h, mu, a_mu, a_muh) / _u2(mu_h, mu, a_mu, a_muh)
    j = _jet_factor(eg, mu, inputs.sigma1, inputs.sigma2, a_mu,
                    mu0=inputs.mu0)
    return c * k_inv * u * j


# --------------------------------------------------------------------------
# hard-collinear, symmetry-preserving power correction xi_ht
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class HigherTwist:
    """Higher-twist matrix elements entering xi_ht.

    Defaults are the QCD sum-rule estimates of B18 Eq. (A.27) (Grozin-Neubert):
    lambda_E^2 = 0.11 +/- 0.06 GeV^2, lambda_H^2 = 0.18 +/- 0.07 GeV^2, with
    the ratio lambda_E^2/lambda_H^2 = 0.5 +/- 0.1 that B18 quotes as the
    better determined combination.  B18 Table 1 uses
    2 lambda_E^2 + lambda_H^2 = (0.25 +/- 0.15) GeV^2.
    """

    lambda_E2: float = 0.11   # GeV^2
    lambda_H2: float = 0.18   # GeV^2


def _lambda_bar(inputs: Inputs):
    """Lambda_bar = m_B - m_b (B18 Table 1), in GeV."""
    return inputs.m_B - inputs.m_b


def _kappa(inputs: Inputs, ht: HigherTwist):
    """Normalisation of the Braun-2017 higher-twist LCDA ansatz, B18 Eq. (A.36).

    kappa^{-1} = Lambda_bar^2 + (2 lambda_E^2 + lambda_H^2)/6
              = (6 Lambda_bar^2 + 2 lambda_E^2 + lambda_H^2)/6 .
    """
    d = (6.0 * _lambda_bar(inputs) ** 2
         + 2.0 * ht.lambda_E2 + ht.lambda_H2)
    return 6.0 / d


def xi_hard_collinear(e_gamma, inputs: Inputs, ht: HigherTwist | None = None):
    """Hard-collinear symmetry-preserving xi_ht(E_gamma), B18 Eqs. (3.5)+(3.9).

    This is the *first* power correction to xi, not xi itself: B18 Eq. (5.1)
    is xi = xi_ht + xi_soft(NLO) + xi_soft(tw-3,4) + xi_soft(tw-5,6), and the
    soft pieces are NOT implemented in this module.

    The 1/E_gamma and 1/m_b terms are evaluated through the model-independent
    LCDA integrals of B18 Eqs. (A.33)-(A.35),

        int domega ln(omega) phi_-^t3(omega) = kappa (lambda_E^2-lambda_H^2)/6 ,
        int domega1/omega1 int domega2/omega2 [psi4+psitilde4] = kappa (lambda_E^2+lambda_H^2),
        int domega1/omega1 int domega2/(omega1+omega2) phi3 = kappa (lambda_E^2-lambda_H^2)/3 ,

    which hold for every profile function f(omega) of the Braun-2017 ansatz
    (B18 Eq. (5.6)), so the result depends only on Lambda_bar, lambda_E^2,
    lambda_H^2 and lambda_B:

        4 E^2 /(e_u f_B m_B) * xi_{1/E}   = -1 - 4 (lambda_E^2+2 lambda_H^2)/D
        4 m_b E/(e_u f_B m_B) * xi_{1/m_b} = Lambda_bar/lambda_B - 2
                                             + 4 (lambda_E^2-lambda_H^2)/D

    with D = 6 Lambda_bar^2 + 2 lambda_E^2 + lambda_H^2.  Uses the second
    representation of Eq. (3.5); the first representation there is equivalent
    only after the EOM relation, so it is not used.  ``xi_hard_collinear_closed``
    implements the equivalent B18 Eq. (5.7) as an independent cross-check.
    """
    ht = HigherTwist() if ht is None else ht
    inputs = inputs
    eg = np.asarray(e_gamma, dtype=float)
    kappa = _kappa(inputs, ht)
    lbar = _lambda_bar(inputs)
    den = 6.0 * lbar**2 + 2.0 * ht.lambda_E2 + ht.lambda_H2
    pref = inputs.e_u * inputs.f_B * inputs.m_B
    # Eq. (3.5), second representation.
    bracket_1overE = (
        -1.0
        + 2.0 * (kappa * (ht.lambda_E2 - ht.lambda_H2) / 6.0)
        - kappa * (ht.lambda_E2 + ht.lambda_H2)
    )
    # Eq. (3.9), second representation.
    bracket_1overmb = (
        lbar / inputs.lambda_B - 2.0
        + 2.0 * (kappa * (ht.lambda_E2 - ht.lambda_H2) / 3.0)
    )
    return (pref / (4.0 * eg**2) * bracket_1overE
            + pref / (4.0 * inputs.m_b * eg) * bracket_1overmb)


def xi_hard_collinear_closed(e_gamma, inputs: Inputs,
                             ht: HigherTwist | None = None):
    """B18 Eq. (5.7): closed form of xi_ht for the Braun-2017 LCDA models.

    xi_ht = -(e_u f_B m_B)/(2 E^2) { 2(lE^2+2 lH^2)/D + 1/2 }
            + (e_u f_B m_B)/(4 m_b E) { Lambda_bar/lambda_B - 2
                                        + 4(lE^2-lH^2)/D } ,
    D = 6 Lambda_bar^2 + 2 lE^2 + lH^2.  Algebraically identical to
    ``xi_hard_collinear``; kept separate because B18 states the closed form is
    exact for that model class, and the equality is tested.
    """
    ht = HigherTwist() if ht is None else ht
    eg = np.asarray(e_gamma, dtype=float)
    lbar = _lambda_bar(inputs)
    den = 6.0 * lbar**2 + 2.0 * ht.lambda_E2 + ht.lambda_H2
    pref = inputs.e_u * inputs.f_B * inputs.m_B
    return (
        -pref / (2.0 * eg**2)
        * (2.0 * (ht.lambda_E2 + 2.0 * ht.lambda_H2) / den + 0.5)
        + pref / (4.0 * inputs.m_b * eg)
        * (lbar / inputs.lambda_B - 2.0
           + 4.0 * (ht.lambda_E2 - ht.lambda_H2) / den)
    )


def _xi_ht_value(e_gamma, inputs: Inputs, xi_ht):
    """Resolve the xi_ht switch: False -> 0, True -> default HigherTwist."""
    if xi_ht is False or xi_ht is None:
        return 0.0
    ht = HigherTwist() if xi_ht is True else xi_ht
    if not isinstance(ht, HigherTwist):
        raise TypeError("xi_ht must be False, True or a HigherTwist instance")
    return xi_hard_collinear(e_gamma, inputs, ht)


def lambda_b_at_mu(inputs: Inputs, mu=None):
    """First inverse moment at mu, first-order BR11 Eq. (2.28).

    lambda_B(mu0)/lambda_B(mu) = 1 + alpha_s(mu0) C_F/(4 pi) ln(mu/mu0)
        [2 - 2 ln(mu/mu0) - 4 sigma_1(mu0)].
    Recorded scheme choice; B18 uses LL evolution of phi_+ for its soft
    corrections, which this module does not implement.
    """
    mu = inputs.mu if mu is None else mu
    a0 = float(alpha_s_3loop(inputs.mu0, inputs.lambda_qcd))
    L = math.log(mu / inputs.mu0)
    ratio = 1.0 + a0 * CF / (4.0 * math.pi) * L * (
        2.0 - 2.0 * L - 4.0 * inputs.sigma1)
    return inputs.lambda_B * ratio


# --------------------------------------------------------------------------
# absolute rates
# --------------------------------------------------------------------------


def _prefactor(inputs: Inputs):
    return (inputs.alpha_em * inputs.G_F**2 * inputs.V_ub**2) / (16.0 * math.pi**2)


def dalitz_density_e(e_gamma, e_lepton, inputs: Inputs, xi=0.0,
                     radiative="none", mask=True, power_corrections=True,
                     xi_ht=False):
    """d^2 Gamma / (dE_gamma dE_l) in GeV^-1 (absolute normalisation).

    B18/BR11 Eq. (2.12) with the folded axial form factor:
        alpha G_F^2 |V|^2/(16 pi^2) m_B^3 (1-x_g)
            [ (1-x_nu)^2 (F_A+F_V)^2 + (1-x_l)^2 (F_A-F_V)^2 ].
    Entries outside the physical region are returned as 0 when ``mask``.
    """
    eg = np.asarray(e_gamma, dtype=float)
    el = np.asarray(e_lepton, dtype=float)
    fv, fa = form_factors(eg, inputs, xi=xi, radiative=radiative,
                          power_corrections=power_corrections, xi_ht=xi_ht)
    xg = x_gamma(eg, inputs)
    xl = x_lepton(el, inputs)
    xnu = 2.0 - xg - xl
    dens = _prefactor(inputs) * inputs.m_B**3 * (1.0 - xg) * (
        (1.0 - xnu) ** 2 * (fa + fv) ** 2 + (1.0 - xl) ** 2 * (fa - fv) ** 2)
    if mask:
        dens = np.where(phase_space_mask(eg, el, inputs), dens, 0.0)
    return dens


def dalitz_density_x(xg, xl, inputs: Inputs, xi=0.0, radiative="none",
                     mask=True, power_corrections=True, xi_ht=False):
    """d^2 Gamma / (dx_gamma dx_l) = (m_B/2)^2 d^2Gamma/(dE_g dE_l).

    ``xg``, ``xl`` are the energy fractions 2E/m_B used by generator-level
    comparisons; the Jacobian is exact for the massless three-body case.
    """
    xg = np.asarray(xg, dtype=float)
    xl = np.asarray(xl, dtype=float)
    eg = xg * inputs.m_B / 2.0
    el = xl * inputs.m_B / 2.0
    return (inputs.m_B / 2.0) ** 2 * dalitz_density_e(
        eg, el, inputs, xi=xi, radiative=radiative, mask=mask,
        power_corrections=power_corrections, xi_ht=xi_ht)


def dalitz_density_cos(e_gamma, cos_theta, inputs: Inputs, xi=0.0,
                       radiative="none", mask=True, power_corrections=True,
                       xi_ht=False):
    """d^2 Gamma / (dE_gamma d cos(theta_l)) in GeV.

    Obtained from the Dalitz density with dE_l/dcos(theta) = E_gamma/2,
    i.e. d^2Gamma/(dE_g dcos) = (E_gamma/2) d^2Gamma/(dE_g dE_l).
    """
    eg = np.asarray(e_gamma, dtype=float)
    el = lepton_energy_from_cos(eg, cos_theta, inputs)
    return 0.5 * eg * dalitz_density_e(
        eg, el, inputs, xi=xi, radiative=radiative, mask=mask,
        power_corrections=power_corrections, xi_ht=xi_ht)


def differential_width_dE(e_gamma, inputs: Inputs, xi=0.0, radiative="none",
                          power_corrections=True, xi_ht=False):
    """dGamma/dE_gamma in GeV^0, B18 Eq. (2.6) = BR11 Eq. (2.13)."""
    eg = np.asarray(e_gamma, dtype=float)
    fv, fa = form_factors(eg, inputs, xi=xi, radiative=radiative,
                          power_corrections=power_corrections, xi_ht=xi_ht)
    xg = x_gamma(eg, inputs)
    dens = (inputs.alpha_em * inputs.G_F**2 * inputs.V_ub**2)
    dens = dens / (48.0 * math.pi**2) * inputs.m_B**4 * (1.0 - xg) * xg**3 * (
        fa**2 + fv**2)
    return dens


def differential_branching_dE(e_gamma, inputs: Inputs, xi=0.0,
                              radiative="none", power_corrections=True,
                              xi_ht=False):
    """dBR/dE_gamma in GeV^-1, with BR = tau_B Gamma/hbar."""
    return differential_width_dE(
        e_gamma, inputs, xi=xi, radiative=radiative,
        power_corrections=power_corrections,
        xi_ht=xi_ht) * inputs.tau_B / HBAR_GEV_S


def partial_width(e_min=0.0, e_max=None, inputs: Inputs | None = None,
                  xi=0.0, radiative="none", power_corrections=True,
                  xi_ht=False):
    """Integral of dGamma/dE_gamma over [e_min, e_max] in GeV.

    ``e_max`` defaults to m_B/2.  The E_l integral is analytic (see
    ``differential_width_dE``), so this quadrature is exact up to its own
    tolerance.  Returns GeV.
    """
    inputs = Inputs() if inputs is None else inputs
    if e_max is None:
        e_max = 0.5 * inputs.m_B
    if e_min < 0 or e_max > 0.5 * inputs.m_B or e_min > e_max:
        raise ValueError("energy window outside [0, m_B/2]")
    if radiative != "none" and e_min <= 0.0:
        raise ValueError(
            "radiative corrections need e_min > 0: the NLL hard coefficient "
            "is undefined at E_gamma = 0")
    if power_corrections and e_min <= 0.0:
        raise ValueError(
            "the truncated power series diverges as 1/E_gamma for "
            "E_gamma -> 0 (dxi ~ 1/E^2), so the total rate with power "
            "corrections is undefined; use e_min >= 1 GeV or "
            "power_corrections=False for the closed-form LP total")
    val, _ = quad(
        lambda e: float(differential_width_dE(
            e, inputs, xi=xi, radiative=radiative,
            power_corrections=power_corrections, xi_ht=xi_ht)),
        e_min, e_max, limit=200, epsabs=1e-18, epsrel=1e-11)
    return val


def partial_branching(e_min=1.0, e_max=None, inputs: Inputs | None = None,
                      xi=0.0, radiative="none", power_corrections=True,
                      xi_ht=False):
    """BR(E_gamma > e_min) for the massless B -> gamma l nu decay.

    Default e_min = 1 GeV is the study signal definition; see the module
    docstring on why the theory expansion is not controlled there.
    """
    inputs = Inputs() if inputs is None else inputs
    return partial_width(e_min, e_max, inputs, xi=xi, radiative=radiative,
                         power_corrections=power_corrections,
                         xi_ht=xi_ht) * inputs.tau_B / HBAR_GEV_S


def total_branching(inputs: Inputs | None = None, xi=0.0, radiative="none",
                    power_corrections=False, xi_ht=False):
    """BR over the full photon-energy range (leading power only by default).

    Any power correction makes the end-point integral divergent; see the
    module docstring.  Passing power_corrections=True raises.
    """
    return partial_branching(0.0, None, inputs, xi=xi, radiative=radiative,
                             power_corrections=power_corrections, xi_ht=xi_ht)


def leading_power_total_width(inputs: Inputs):
    """Closed form of the tree-level LP total width (exact check).

    Gamma_LP = alpha G_F^2 |V_ub|^2 e_u^2 f_B^2 m_B^5 / (288 pi^2 lambda_B^2),
    from integrating B18 Eq. (2.6) with F_V = F_A = LP.
    """
    return (
        inputs.alpha_em * inputs.G_F**2 * inputs.V_ub**2 * inputs.e_u**2
        * inputs.f_B**2 * inputs.m_B**5
        / (288.0 * math.pi**2 * inputs.lambda_B**2)
    )


def leading_power_fraction(e_min, inputs: Inputs):
    """Fraction of the tree-level LP rate with E_gamma > e_min.

    With x = 2E_gamma/m_B and F_V = F_A = c/E_gamma, the integrand of
    B18 Eq. (2.6) is proportional to (1-x) x^3 / x^2 = x (1-x), so
        fraction = int_{x_c}^1 x(1-x) dx / int_0^1 x(1-x) dx
                 = 1 - 3 x_c^2 + 2 x_c^3 .
    """
    xc = 2.0 * e_min / inputs.m_B
    if xc < 0 or xc > 1:
        raise ValueError("e_min outside [0, m_B/2]")
    return 1.0 - 3.0 * xc**2 + 2.0 * xc**3


def leading_power_total_branching(inputs: Inputs):
    """BR of the tree-level LP total rate."""
    return leading_power_total_width(inputs) * inputs.tau_B / HBAR_GEV_S


def leading_power_partial_branching(e_min, inputs: Inputs):
    """BR(E_gamma > e_min) in the pure tree-level leading power."""
    return (leading_power_total_width(inputs) * leading_power_fraction(
        e_min, inputs) * inputs.tau_B / HBAR_GEV_S)


# --------------------------------------------------------------------------
# published reference values and benchmark table
# --------------------------------------------------------------------------

# B18 Fig. 4 black dash-dot curves: the model-independent higher-twist
# (1/2)(F_V - F_A) = dxi, identical in all three panels because dxi does not
# depend on lambda_B.  Digitised from plots/Deltaxi.pdf (vector PDF shipped
# with the arXiv source) at the x positions below; the digitisation
# uncertainty is about 0.3% of the plotted value.
PUBLISHED_DELTA_XI = {
    "source": "arXiv:1804.04962 Fig. 4 (Deltaxi.pdf), black dash-dotted curves",
    "m_b_GeV": 4.8,
    "f_B_GeV": 0.192,
    "m_B_GeV": 5.27929,
    "points": [
        # E_gamma [GeV], (F_V - F_A)/2 = dxi(E_gamma)
        (1.50, None),
        (1.60, None),
        (2.00, None),
        (2.40, None),
        (2.60, None),
    ],
}

# B18 Sec. 5, after Eq. (5.12): F_V at E_gamma = 2 GeV, lambda_B = 0.35 GeV,
# B18 Fig. 4, black dash-dotted curve: Delta xi = (F_V - F_A)/2, digitised
# from plots/Deltaxi.pdf in the arXiv e-print.  The curve is identical in all
# three panels because Delta xi does not depend on lambda_B.  Absolute
# digitisation uncertainty ~2e-4.
PUBLISHED_DELTA_XI_FIG4 = {
    1.5: 0.05162,
    1.6: 0.04400,
    1.7: 0.03776,
    1.8: 0.03259,
    2.0: 0.02464,
    2.2: 0.01891,
    2.4: 0.01467,
    2.6: 0.01145,
}

# F_V(E_gamma = 2 GeV, lambda_B = 0.35 GeV) for the two extreme first
# logarithmic moments of B18's sigma-hat convention (Eq. 5.2), with all other
# parameters at their central values and f_B not included in the error.  These
# numbers contain the full B18 chain, i.e. LP NLL + xi(soft) + higher twist;
# this module implements LP NLL + dxi + xi_ht, so the difference is the soft
# part of xi.  They are quoted, not reproduced, and benchmarks() reports the
# gap.
PUBLISHED_FV = {
    "source": "arXiv:1804.04962 Sec. 5, Eq. after (5.12)",
    "e_gamma_GeV": 2.0,
    "lambda_B_GeV": 0.35,
    "sigma1_hat_plus_0.693": (0.258, +0.021, -0.024),
    "sigma1_hat_minus_0.693": (0.435, +0.025, -0.030),
}

# BR11 quotes this alpha_s value in Table 1 together with
# Lambda_MS^(4) = 0.291552 GeV and mu_0 = 1 GeV.  The value is reproduced
# exactly by alpha_s_3loop(1.5 GeV) (see benchmarks()), so the table's scale
# label and the Lambda convention are not mutually consistent; the number is
# used as a check of the three-loop running and constants only.
PUBLISHED_ALPHA_S = {
    "source": "arXiv:1110.3228 Table 1 (also arXiv:1804.04962 Table 1)",
    "lambda_qcd_GeV": 0.291552,
    "quoted": 0.348929,
    "reproduced_at_mu_GeV": 1.5,
}

EULER_GAMMA = 0.5772156649015329


def sigma1_from_sigma1_hat(sigma1_hat, lambda_B, mu0=1.0):
    """Convert B18's normalised first log moment to BR11's sigma_1.

    B18 Eq. (5.2) relates the two conventions through
        sigma_1(B18) = ln(lambda_B e^{gamma_E}/mu_0) * sigma_hat_1 ,
    while BR11 uses sigma_1 = <ln(mu_0/omega)>.  Mixing them silently shifts
    the LP NLL factor; this helper makes the conversion explicit.
    """
    return math.log(lambda_B * math.exp(EULER_GAMMA) / mu0) * sigma1_hat


def _chain(inputs: Inputs):
    """Cumulative rate chain with the exact quadrature cross-check."""
    out = {}
    for e_min in (1.0, 1.5):
        key = f"E_gt_{e_min:g}GeV"
        lp = partial_branching(e_min, inputs=inputs, power_corrections=False)
        out[key] = {
            "tree_leading_power": lp,
            "LP_quadrature": partial_width(
                e_min, None, inputs, power_corrections=False)
            * inputs.tau_B / HBAR_GEV_S,
            "plus_dxi_and_contact": partial_branching(e_min, inputs=inputs),
            "plus_NLL": partial_branching(e_min, inputs=inputs,
                                          radiative="nll"),
            "plus_xi_ht": partial_branching(e_min, inputs=inputs, xi_ht=True),
            "plus_NLL_plus_xi_ht": partial_branching(
                e_min, inputs=inputs, radiative="nll", xi_ht=True),
        }
    return out


def benchmarks(inputs: Inputs | None = None):
    """Numbers that check this module against published statements.

    The "named_benchmark" entry is the complete model this module stands
    behind: tree/NLL leading power + the analytic symmetry-breaking dxi +
    optional hard-collinear xi_ht, massless leptons.  It is NOT the B18
    prediction (the soft parts of xi are missing) and is never labelled as
    one.
    """
    inputs = Inputs() if inputs is None else inputs
    paper = PAPER_INPUTS
    eg = np.array([1.5, 1.6, 2.0, 2.4, 2.6])
    fv, fa = form_factors(eg, paper)
    fig4 = np.array(list(PUBLISHED_DELTA_XI_FIG4.values()))
    fig4_eg = np.array(list(PUBLISHED_DELTA_XI_FIG4.keys()))
    fv_chain = {}
    for tag, s1hat in (("sigma1_hat_plus_0.693", +0.693),
                       ("sigma1_hat_minus_0.693", -0.693)):
        sc = replace(paper, sigma1=sigma1_from_sigma1_hat(
            s1hat, PUBLISHED_FV["lambda_B_GeV"], paper.mu0))
        lp = float(leading_power_form_factor(2.0, sc, radiative="nll"))
        dxi = float(delta_xi(2.0, sc))
        ht = float(xi_hard_collinear(2.0, sc))
        fv_chain[tag] = {
            "sigma1_BR11_convention": sc.sigma1,
            "LP_times_R": lp,
            "dxi": dxi,
            "xi_ht": ht,
            "F_V_this_module": lp + dxi + ht,
            "F_V_published_full_B18": PUBLISHED_FV[tag][0],
            "ratio_this_module_over_published": (
                (lp + dxi + ht) / PUBLISHED_FV[tag][0]),
        }
    out = {
        "module": "studies/bplus_lnugamma/theory.py",
        "source": "arXiv:1804.04962v1 (B18), arXiv:1110.3228 (BR11)",
        "inputs_used": "PAPER_INPUTS (B18 Table 1 unless stated)",
        "named_benchmark": {
            "model": "tree/NLL leading power + analytic dxi + optional "
                     "hard-collinear xi_ht, massless leptons",
            "scheme": "lambda_B at mu_0 = 1 GeV in the LP prefactor "
                      "(evolve_lambda_b=False), R at mu = 1.5 GeV, "
                      "mu_h = m_b; sigma_1 in BR11's ln(mu_0/omega) "
                      "convention",
            "not_included": "soft parts of xi (NLO, twist-3,4, twist-5,6); "
                            "massive-lepton terms; QED corrections to "
                            "power-suppressed terms",
            "chain_BR": _chain(paper),
            "note": "the total rate with power corrections is undefined "
                    "(1/E_gamma endpoint divergence); only E_gamma > E_min "
                    "entries are meaningful",
        },
        "alpha_s_3loop": {
            "mu_GeV": [1.0, 1.5, 2.0, float(paper.m_b)],
            "value": [float(alpha_s_3loop(m, paper.lambda_qcd))
                      for m in (1.0, 1.5, 2.0, paper.m_b)],
            "published_quoted": PUBLISHED_ALPHA_S,
        },
        "delta_xi_vs_B18_Fig4": {
            "e_gamma_GeV": fig4_eg.tolist(),
            "this_module": delta_xi(fig4_eg, paper).tolist(),
            "published_digitised": fig4.tolist(),
            "max_abs_difference": float(np.max(np.abs(
                delta_xi(fig4_eg, paper) - fig4))),
        },
        "form_factors_at_2GeV": {
            "F_V": float(fv[2]),
            "F_A_including_contact": float(fa[2]),
            "F_A_minus_F_V": float(axial_minus_vector(2.0, paper)),
            "BR11_Eq_2_14": float(
                (paper.f_B / 2.0) * (
                    paper.e_l - paper.e_b * paper.m_B / paper.m_b
                    - paper.e_u * paper.m_B / (2.0 * 2.0))),
            "chain_vs_published": fv_chain,
        },
        "rate_tree_leading_power": {
            "lambda_B_GeV": paper.lambda_B,
            "total_BR": leading_power_total_branching(paper),
            "BR_Eg_gt_1GeV": leading_power_partial_branching(1.0, paper),
            "BR_Eg_gt_1GeV_quadrature": partial_branching(
                1.0, inputs=paper, power_corrections=False),
        },
        "rate_defaults": {
            "lambda_B_GeV": inputs.lambda_B,
            "alpha_em": inputs.alpha_em,
            "BR_total_tree_LP": leading_power_total_branching(inputs),
            "BR_Eg_gt_1GeV_tree_LP_only": partial_branching(
                1.0, inputs=inputs, power_corrections=False),
            "BR_Eg_gt_1GeV_incl_power_corrections": partial_branching(
                1.0, inputs=inputs),
            "dGamma_dE_at_2GeV_tree_LP": float(
                differential_width_dE(2.0, inputs)),
        },
        "implementation": {
            "implemented": ["exact massless Dalitz kinematics and mask",
                            "absolute Dalitz / single-differential rate",
                            "tree-level LP form factor",
                            "analytic symmetry-breaking dxi (B18 Eq. 2.9)",
                            "optional LP NLL factor R (BR11)",
                            "optional hard-collinear xi_ht (B18 Eq. 5.7)",
                            "partial BR + closed-form LP checks"],
            "not_implemented": ["xi: soft NLO, twist-3,4, twist-5,6",
                                "massive-lepton terms",
                                "QED corrections to power-suppressed terms"],
        },
    }
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--json", action="store_true",
                        help="print the benchmark table as JSON")
    parser.add_argument("--e-min", type=float, default=1.0,
                        help="photon-energy cut in GeV (default 1.0)")
    args = parser.parse_args(argv)
    table = benchmarks()
    table["rate_defaults"]["BR_above_e_min_incl_power_corrections"] = (
        partial_branching(args.e_min))
    table["rate_defaults"]["e_min_GeV"] = args.e_min
    if args.json:
        print(json.dumps(table, indent=2, sort_keys=True))
        return 0
    print(__doc__.split("Sources")[0].strip())
    print("\nbenchmarks:")
    print(json.dumps(table, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
