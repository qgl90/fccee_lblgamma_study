"""Decay-time columns of a two-track radiative B candidate (b_decay_time.h).

``<prefix>_t`` is the reference decay time, with the B flying from the primary vertex along its reconstructed momentum
(PI decision 2026-12-23); ``<prefix>_t_err`` its error estimate; ``<prefix>_t_vertex`` the usual vertex-only time;
``<prefix>_t_valid`` the fit flag. ``<prefix>_t_true`` is truth, for matched candidates only. All in ps.
"""
import json
from pathlib import Path

HEADER = "b_decay_time.h"
RESOLUTIONS = Path(__file__).resolve().parents[2] / "docs/data/calo_v4_review_20261223.json"
TABLE = "calo_designs_v4.json"


def photon_resolution(design=None, table=TABLE):
    """(angle [rad], relative energy) of the photon, one average per design, measured on the K* gamma sample."""
    design = design or "delphes"
    if design != "delphes" and Path(table).name != TABLE:
        raise ValueError(f"photon resolutions are only known for {TABLE}, not {table}")
    known = json.loads(RESOLUTIONS.read_text())["samples"]["kst"]["designs"]
    key = "delphes_input" if design == "delphes" else f"v4/{design}"
    if key not in known:
        raise ValueError(f"no photon resolution for design {design} in {RESOLUTIONS}")
    return 1e-3 * known[key]["angle_median_mrad"] / 1.177, 1e-2 * known[key]["energy_half68_pct"]  # 2D median -> 1D sigma


def attach(df, prefix, view, columns, mass, resolution):
    """``columns``: expressions of the first track, second track, photon index vectors."""
    first, second, photon = columns
    df = df.Define(f"{prefix}_decay_time", f"FCCAnalyses::BDecayTime::compute({view.particles}, EFlowTrack_1, "
                   f"PrimaryVertexObject, {first}, {second}, {photon}, {mass!r}, {resolution[0]!r}, {resolution[1]!r})")
    for name, field in (("t", "t_direction"), ("t_err", "t_direction_err"), ("t_vertex", "t_vertex"), ("t_valid", "valid")):
        df = df.Define(f"{prefix}_{name}", f"{prefix}_decay_time.{field}")
    return df


def attach_truth(df, prefix, b_index, first, reco_mc_index, mass):
    return df.Define(f"{prefix}_t_true", f"FCCAnalyses::BDecayTime::true_time({b_index}, {first}, {reco_mc_index}, "
                     f"Particle, MCParents, {mass!r})")


def branches(prefix):
    return [f"{prefix}_{n}" for n in ("t", "t_err", "t_vertex", "t_valid", "t_true")]
