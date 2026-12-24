"""Directional B+ -> lepton photon neutrino observables (GeV; no truth required).

Four-vectors are (E, px, py, pz). Direction is an external estimate of the
B flight direction, not necessarily the lepton/photon or thrust direction.
Keep both solutions; selecting one requires independent measured information.
"""
from math import copysign, hypot, isfinite, sqrt

B_MASS = 5.27934


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _direction(visible, direction):
    n = hypot(*direction)
    if n == 0 or not isfinite(n):
        raise ValueError('flight direction must be finite and nonzero')
    unit = tuple(x / n for x in direction)
    longitudinal = _dot(visible[1:], unit)
    pt = hypot(*(p - longitudinal * u for p, u in zip(visible[1:], unit)))
    return unit, longitudinal, pt


def _mass2(p):
    return (p[0] - hypot(*p[1:])) * (p[0] + hypot(*p[1:]))


def corrected_mass(visible, direction):
    """Minimum parent mass with a massless invisible particle along this flight constraint."""
    _, _, pt = _direction(visible, direction)
    return sqrt(max(0., _mass2(visible)) + pt * pt) + pt


def massless_solutions(visible, direction, parent_mass=B_MASS):
    """Positive-flight solutions imposing the B mass and (p_B-p_vis)^2=0.

    Returns B four-vectors in ascending momentum, including no solution when
    the corrected mass exceeds the assumed B mass. No constraint projection.
    """
    unit, longitudinal, pt = _direction(visible, direction)
    energy = visible[0]
    v2 = _mass2(visible)
    if energy <= 0 or parent_mass <= 0 or v2 < -1e-10 * energy**2:
        raise ValueError('expected a future timelike or lightlike visible system and positive parent mass')
    v2 = max(0., v2)
    m2 = parent_mass**2
    # -A p_B**2 + 2 C p_parallel p_B + C**2 - E_vis**2 m_B**2 = 0
    # with A = m_vis**2 + p_T**2 and C = (m_B**2 + m_vis**2) / 2.
    a = v2 + pt**2
    c = (m2 + v2) / 2.
    if a > 1e-14 * energy**2:
        disc = c**2 - a * m2
        if disc < -1e-12 * c**2:
            return ()
        center = c * longitudinal
        spread = energy * sqrt(max(0., disc))
        if spread == 0:
            roots = (center / a,)
        else:
            shifted = center + copysign(spread, center)
            roots = (shifted / a, (energy**2 * m2 - c**2) / shifted)
    else:
        if longitudinal == 0:
            return ()
        roots = ((energy**2 * m2 - c**2) / (2. * c * longitudinal),)
    solutions = []
    for p in sorted(roots):
        eb = hypot(parent_mass, p)
        if p <= 0 or eb <= energy:
            continue
        # Squaring loses the sign of C + p_B p_parallel.
        if c + p * longitudinal <= 0:
            continue
        solutions.append((eb, *(p * u for u in unit)))
    return tuple(solutions)


def rest_energy(particle, parent):
    """Energy in the rest frame of the supplied timelike parent estimate."""
    return (particle[0] * parent[0] - _dot(particle[1:], parent[1:])) / sqrt(_mass2(parent))
