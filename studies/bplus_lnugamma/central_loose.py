#!/usr/bin/env python3
"""Loose, truth-blind B+ -> l+ nu gamma candidates on one central Z->bb file.

Question
--------
Can an official central Winter2023 IDEA ``p8_ee_Zbb_ecm91`` EDM4hep file be
read directly (uproot, no FCCAnalyses) into a reproducible *pilot* inventory of
loose visible lepton + photon candidates, with (i) an event-level
missing-momentum reconstruction, (ii) a b-event / hemisphere proxy built only
from reconstructed tracks, and (iii) event and candidate cutflows?  Generator
ancestry is attached **after** candidate building, only to label which physics
source each surviving loose pair resembles.

What is reconstructed (no MC truth enters any selection)
-------------------------------------------------------
* charged leptons: the Delphes/IDEA ``Electron`` and ``Muon`` subsets, which
  already carry the card identification turn-on (E >= 2 GeV, |eta| <= 3);
* photons: every ``EFlowPhoton`` cluster in ``ReconstructedParticles`` with
  E >= 0.5 GeV, i.e. looser than the card-level ``Photon`` subset, which is
  kept as a per-candidate flag;
* missing momentum: ``p_miss = -sum(p_vis)`` and ``E_miss = sqrt(s) - sum(E_vis)``;
* hemisphere axis: thrust axis from all reconstructed particles, the same
  algorithm as ``FCCAnalyses::Algorithms::calculate_thrust``;
* b-event / hemisphere proxy: charged tracks with |d0|/sigma(d0) > 4 and
  pT > 1 GeV per thrust hemisphere.  The EDM4hep file has **no** reconstructed
  vertex collection, so the origin is the primary-vertex proxy and no vertex
  fit is performed;
* per pair: m(l gamma), corrected mass, and the shared directional
  reconstruction from ``kinematics.py`` (hemisphere direction + m(B) +
  massless-neutrino constraint), keeping **both** massless solutions.

Semantics that must not be blurred
----------------------------------
* ``m_corr`` is the **unsigned** minimum parent mass of
  ``kinematics.corrected_mass`` for the assumed direction.  It is not a signed
  LHCb-style corrected mass, and no mass hypothesis is selected.
* The hybrid reconstruction returns two B four-vectors.  No solution is
  preferred: the E*(gamma) > 1 GeV requirement used as a cut requires **both**
  solutions to pass (conservative), while the "at least one solution" count is
  reported separately as the optimistic bound.
* E*(gamma) > 1 GeV at generator level is a fiducial definition.  Its
  reconstructed counterpart here is a proxy, not a validated cut.

Truth enters only in labels attached after the selection (columns prefixed
``mc_``) and in aggregated closure/diagnostic checks reported in the manifest.

Outputs (all directly in ``--out-dir``): ``manifest.json``, ``events.csv``,
``candidates.csv``, ``cutflow_event.csv``, ``cutflow_candidate.csv``,
``composition.csv``, ``summary.json``, ``note.md`` and ``plots/*.png``.
``--tag`` only labels the run (it does not change the output path) so batch
wrappers can tar a single flat directory.
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

_HERE = Path(__file__).resolve().parent
REPO = _HERE.parents[1]
sys.path.insert(0, str(_HERE))
# Shared, dependency-free directional kinematics (B mass constraint plus a
# massless invisible particle).  Reusing it keeps the central diagnostic
# identical to the signal benchmark instead of maintaining a second
# implementation.
from kinematics import (  # noqa: E402
    B_MASS,
    corrected_mass as shared_corrected_mass,
    massless_solutions,
    rest_energy,
)

DEFAULT_CONFIG = REPO / "config/studies/bs2mumugamma_zbb_pilot.yaml"
DEFAULT_OUT = REPO / "outputs/studies/bplus_lnugamma/central_pilot"

# sqrt(s) is the Z-pole value of the generator card
# (cards/p8_ee_Zbb_ecm91_EVTGEN.cmd); the EDM4hep file does not store the beam
# energy.  m(B+) comes from the shared kinematics module (PDG B+- mass).
M_PI0 = 0.1349768
M_B_PLUS = B_MASS
SQRT_S_Z = 91.188

# Reconstruction-level definitions (all overridable from the CLI).
PHOTON_MIN_ENERGY = 0.5      # GeV, lab frame; looser than the card's 2 GeV ID
LEPTON_MIN_MOMENTUM = 2.0    # GeV, matches the IDEA card identification turn-on
DISPLACED_SIG = 4.0          # |d0| / sigma(d0)
DISPLACED_MIN_PT = 1.0       # GeV
PI0_WINDOW = 0.015           # GeV, loose gamma-gamma pi0 veto half-window
NEUTRAL_VETO_ENERGY = 0.5     # GeV, fixed lab-frame partner threshold
NEUTRAL_VETO_WINDOWS = json.loads(
    (Path(__file__).resolve().parents[2] / "docs/data/gg_pi0_veto_designs_angular_20261206.json").read_text()
)["configs"]["idea_delphes|tower (closure)"]["windows_gev"]
INVARIANT_MASS_POLICY = "symmetric_same_hemisphere_invariant_mass"
ISO_CONE = 0.3               # Delta R
ISO_MAX = 0.5                # charged isolation / p(lepton)
EGAMMA_STAR_MIN = 1.0        # GeV, generator fiducial mirrored at reco level
MVIS_MAX = 5.0               # GeV, visible l-gamma mass upper bound
MCORR_MIN = 3.0              # GeV, loose one-sided corrected-mass floor

RP = "ReconstructedParticles/ReconstructedParticles."
TRK = "EFlowTrack/EFlowTrack."
TS = "EFlowTrack_1/EFlowTrack_1."
MC = "Particle/Particle."

BRANCHES = [
    RP + "energy", RP + "momentum.x", RP + "momentum.y", RP + "momentum.z",
    RP + "mass", RP + "charge", RP + "type",
    RP + "tracks_begin", RP + "tracks_end",
    RP + "clusters_begin", RP + "clusters_end",
    "ReconstructedParticles#0/ReconstructedParticles#0.collectionID",
    "ReconstructedParticles#0/ReconstructedParticles#0.index",
    "ReconstructedParticles#1/ReconstructedParticles#1.collectionID",
    "ReconstructedParticles#1/ReconstructedParticles#1.index",
    "Electron#0/Electron#0.collectionID", "Electron#0/Electron#0.index",
    "Muon#0/Muon#0.collectionID", "Muon#0/Muon#0.index",
    "Photon#0/Photon#0.collectionID", "Photon#0/Photon#0.index",
    TRK + "trackStates_begin",
    TS + "D0", TS + "Z0", TS + "covMatrix[21]",
    "MissingET/MissingET.momentum.x", "MissingET/MissingET.momentum.y",
    MC + "PDG", MC + "generatorStatus", MC + "mass",
    MC + "momentum.x", MC + "momentum.y", MC + "momentum.z",
    MC + "parents_begin", MC + "parents_end",
    "Particle#0/Particle#0.index", "Particle#0/Particle#0.collectionID",
    "MCRecoAssociations#0/MCRecoAssociations#0.index",
    "MCRecoAssociations#0/MCRecoAssociations#0.collectionID",
    "MCRecoAssociations#1/MCRecoAssociations#1.index",
    "MCRecoAssociations#1/MCRecoAssociations#1.collectionID",
]

EVENT_FIELDS = [
    "input_file", "event_entry", "n_rp", "n_charged", "n_neutral",
    "n_eflow_photon", "n_lep_card", "n_lep_loose", "n_photon_loose", "n_pairs",
    "e_vis", "px_vis", "py_vis", "pz_vis",
    "e_miss", "px_miss", "py_miss", "pz_miss", "m_miss2",
    "met_delphes_pt", "met_consistency", "met_convention",
    "thrust", "thrust_x", "thrust_y", "thrust_z",
    "e_hemi0", "e_hemi1",
    "px_hemi0", "py_hemi0", "pz_hemi0",
    "px_hemi1", "py_hemi1", "pz_hemi1",
    "n_disp_hemi0", "n_disp_hemi1",
    "b_proxy_score", "n_disp_tracks",
]

CAND_FIELDS = [
    "input_file", "event_entry", "candidate_slot", "candidates_in_event",
    "lepton_rp_index", "lepton_flavour", "lepton_charge",
    "lepton_e", "lepton_p", "lepton_pt", "lepton_eta", "lepton_phi",
    "lepton_iso_charged", "lepton_iso_neutral",
    "photon_rp_index", "photon_e", "photon_pt", "photon_eta", "photon_phi",
    "photon_in_card_id", "photon_dr_lepton",
    "photon_mgg_min", "photon_mgg_pi0_distance",
    "lepton_hemi", "photon_hemi", "same_hemisphere", "hemi",
    "m_vis", "pt_vis", "qt_axis", "m_corr",
    "hybrid_n_roots", "hybrid_b_momentum_max", "hybrid_b_momentum_min",
    "e_gamma_star_max", "e_gamma_star_min", "e_gamma_star_ambiguity",
    "e_lepton_star_max", "cos_theta_star_lgamma",
    "e_miss_hemi", "p_miss_axis_hemi", "e_miss_event", "m_miss2_event",
    "n_disp_hemi", "n_disp_other",
    "pass_same_hemi", "pass_b_proxy",
    "pass_b_proxy_same_hemi", "pass_b_proxy_opposite_hemi",
    "pass_b_proxy_either_hemi", "pass_b_proxy_both_hemi",
    "pass_egstar", "pass_egstar_any",
    "pass_mvis", "pass_mcorr", "pass_pi0veto", "pass_iso",
    "pass_all", "pass_all_opposite_hemi_tag",
    "pass_all_either_hemi_tag", "pass_all_both_hemi_tag",
    "tag_pi0_500", "tag_eta_500", "pass_neutral_veto_500",
    "mc_lepton_assoc", "mc_lepton_pdg", "mc_lepton_origin",
    "mc_lepton_has_b_ancestor", "mc_lepton_has_b_quark_ancestor",
    "mc_lepton_b_ancestor_pdg", "mc_lepton_b_ancestor_index",
    "mc_photon_assoc", "mc_photon_pdg", "mc_photon_origin",
    "mc_photon_has_b_ancestor", "mc_photon_has_b_quark_ancestor",
    "mc_photon_b_ancestor_pdg", "mc_photon_b_ancestor_index",
    "mc_same_b_ancestor", "mc_pair_class",
]

CAND_CUTS = [
    ("c1_same_hemisphere", "pass_same_hemi"),
    ("c2_b_hemisphere_proxy", "pass_b_proxy"),
    ("c3_egstar_gt_1gev_both_roots", "pass_egstar"),
    ("c4_visible_mass_lt_5gev", "pass_mvis"),
    ("c5_corrected_mass_gt_3gev", "pass_mcorr"),
    ("c6_loose_pi0_veto", "pass_pi0veto"),
    ("c7_loose_lepton_isolation", "pass_iso"),
]

EVENT_CUTS = [
    ("e1_ge1_reco_particle", "n_rp"),
    ("e2_ge1_loose_lepton", "n_lep_loose"),
    ("e3_ge1_loose_photon", "n_photon_loose"),
]


# --------------------------------------------------------------------------
# small pure helpers (unit-tested without file access)
# --------------------------------------------------------------------------
def wilson_interval(k: int, n: int, z: float = 1.0) -> tuple[float, float]:
    """Wilson score interval; default z=1 gives a 68% (1 sigma) interval."""
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return (max(0.0, centre - half), min(1.0, centre + half))


def _valence(pdg: int) -> int:
    n = abs(int(pdg))
    while n >= 10000:  # drop excitation/technicolor prefixes
        n %= 10000
    return n


def is_hadron(pdg: int) -> bool:
    return _valence(pdg) >= 100


def is_heavy_hadron(pdg: int, quark: int) -> bool:
    """True for a hadron whose leading valence quark is ``quark`` (4 or 5)."""
    n = _valence(pdg)
    if n < 100:
        return False
    lead = n // 1000 if n >= 1000 else n // 100
    return lead == quark


def is_b_hadron(pdg: int) -> bool:
    return is_heavy_hadron(pdg, 5)


def is_c_hadron(pdg: int) -> bool:
    return is_heavy_hadron(pdg, 4)


def is_light_meson(pdg: int) -> bool:
    """pi/K/eta-like bound state: two-quark meson without b or c valence."""
    n = _valence(pdg)
    if n < 100 or n >= 1000:
        return False
    return n // 100 in (1, 2, 3)


def thrust_axis(px, py, pz):
    """Thrust value and axis, matching FCCAnalyses calculate_thrust.

    Tries the reference direction orthogonal to every particle pair, sums the
    particles with the sign of their projection on it, then maximises the
    signed sum over the four +-p_i +-p_j assignments.
    """
    p = np.stack([np.asarray(px, float), np.asarray(py, float),
                  np.asarray(pz, float)], axis=1)
    mag = np.linalg.norm(p, axis=1)
    keep = mag > 0.0
    p, mag = p[keep], mag[keep]
    if len(p) < 2:
        axis = p[0] / mag[0] if len(p) == 1 else np.zeros(3)
        return (-1.0 if len(p) < 2 else 1.0), axis
    i, j = np.triu_indices(len(p), 1)
    n = np.cross(p[i], p[j])
    nn = np.linalg.norm(n, axis=1)
    good = nn > 1e-9
    if not np.any(good):
        axis = p[0] / mag[0]
        return 1.0, axis
    i, j, n, nn = i[good], j[good], n[good], nn[good]
    n = n / nn[:, None]
    signs = np.sign(p @ n.T)                      # (n_particles, n_pairs)
    part = signs.T @ p                            # (n_pairs, 3)
    pi, pj = p[i], p[j]
    cands = np.concatenate([part + pi + pj, part + pi - pj,
                            part - pi + pj, part - pi - pj], axis=0)
    norms = np.linalg.norm(cands, axis=1)
    best = int(np.argmax(norms))
    return float(norms[best] / mag.sum()), cands[best] / norms[best]


def eta_of(px: float, py: float, pz: float) -> float:
    p = math.sqrt(px * px + py * py + pz * pz)
    if p <= 0.0:
        return 0.0
    if abs(pz) >= p:
        return math.copysign(40.0, pz)
    return 0.5 * math.log((p + pz) / (p - pz))


def delta_phi(a: float, b: float) -> float:
    d = (a - b + math.pi) % (2.0 * math.pi) - math.pi
    return abs(d)


def delta_r(eta1: float, phi1: float, eta2: float, phi2: float) -> float:
    return math.hypot(eta1 - eta2, delta_phi(phi1, phi2))


def classify_lepton(pdg, parent_pdg):
    """Origin class of a reconstructed lepton from its associated MCParticle."""
    if pdg is None:
        return "no_association"
    if abs(int(pdg)) not in (11, 13):
        return "fake_lepton"
    if parent_pdg is None:
        return "prompt"
    papdg = abs(int(parent_pdg))
    if is_b_hadron(papdg):
        return "b_hadron"
    if is_c_hadron(papdg):
        return "c_hadron"
    if papdg == 15:
        return "tau"
    if papdg == 22:
        return "conversion"
    if is_light_meson(papdg):
        return "light_meson_decay"
    if papdg in (23, 24, 11, 13):
        return "electroweak"
    return "other"


def classify_photon(pdg, parent_pdg, parent_status):
    """Origin class of a reconstructed photon from its associated MCParticle."""
    if pdg is None:
        return "no_association"
    if abs(int(pdg)) != 22:
        return "cluster_non_photon"
    if parent_pdg is None:
        return "other"
    papdg = abs(int(parent_pdg))
    if papdg == 111:
        return "pi0"
    if papdg in (221, 331):
        return "eta"
    if is_b_hadron(papdg):
        return "b_direct"
    if is_c_hadron(papdg):
        return "c_direct"
    if papdg == 15:
        return "tau"
    if papdg in (11, 13):
        if parent_status in (4, 21, 41, 42, 43):
            return "isr_beam"
        return "bremsstrahlung"
    if is_light_meson(papdg) or papdg in (310, 130, 223, 333, 113):
        return "other_neutral_meson"
    if papdg in (1, 2, 3, 4, 5, 6, 21):
        return "parton_fsr"
    return "other"


def pair_class(lep_assoc: bool, ph_assoc: bool, lep_origin: str,
               ph_origin: str, lep_b_index, ph_b_index,
               lep_b_quark: bool, ph_b_quark: bool) -> str:
    """Topology label for an l+gamma pair from attached ancestry only."""
    if not (lep_assoc and ph_assoc):
        return "incomplete_ancestry"
    if lep_origin == "fake_lepton":
        return "fake_lepton"
    if ph_origin == "cluster_non_photon":
        return "photon_fake"
    if lep_b_index is not None and ph_b_index is not None:
        if lep_b_index == ph_b_index:
            if ph_origin == "b_direct":
                return "same_B_direct_photon"
            if ph_origin == "pi0":
                return "same_B_pi0"
            if ph_origin == "eta":
                return "same_B_eta"
            if ph_origin == "other_neutral_meson":
                return "same_B_other_neutral_meson"
            return "same_B_other"
        return "different_B"
    if lep_b_index is not None:
        if ph_b_quark:
            return "b_lepton_bjet_fragment_photon"
        if ph_origin == "isr_beam":
            return "b_lepton_isr_photon"
        return "b_lepton_nonb_photon"
    if lep_origin == "fake_lepton":
        return "other"
    return "no_b_lepton"


def _f(value, nd: int = 6):
    """CSV float formatting; missing/non-finite values stay explicit blanks."""
    if value is None:
        return ""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return value
    if not math.isfinite(v):
        return ""
    return round(v, nd)


# --------------------------------------------------------------------------
# input handling
# --------------------------------------------------------------------------
def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def config_glob(config_path: Path) -> str:
    try:
        import yaml  # local import so the module works without PyYAML
    except ImportError:  # pragma: no cover
        return ("/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/"
                "IDEA/p8_ee_Zbb_ecm91/events_*.root")
    cfg = yaml.safe_load(config_path.read_text())
    return cfg["samples"]["zbb"]["input_glob"]


def resolve_input(spec: str, entry_index: int) -> list[Path]:
    import glob as _glob
    paths = sorted(Path(p) for p in _glob.glob(spec))
    if not paths:
        matches = [Path(spec)] if Path(spec).is_file() else []
        if not matches:
            raise SystemExit(f"input glob matches no file: {spec}")
        return matches
    if entry_index >= len(paths) or entry_index < 0:
        raise SystemExit(f"--entry-index {entry_index} outside {len(paths)} files")
    return paths


def git_revision() -> dict:
    try:
        rev = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"],
                               capture_output=True, text=True, check=True).stdout.splitlines()
    except Exception:
        return {"revision": None, "modified_paths": None}
    return {"revision": rev, "modified_paths": len(dirty)}


# --------------------------------------------------------------------------
# per-event readings
# --------------------------------------------------------------------------
class Event:
    """Plain containers for one event, filled from pre-converted lists."""

    __slots__ = ("entry", "e", "px", "py", "pz", "mass", "charge", "typ",
                 "tb", "te", "cb", "ce", "clu_cid", "clu_idx", "trk_cid",
                 "trk_idx", "ele", "muo", "pho", "ts", "d0", "z0", "cov0",
                 "met_x", "met_y", "assoc_r", "assoc_m")

    def __init__(self, entry, data, i):
        self.entry = entry
        self.e = data[RP + "energy"][i]
        self.px = data[RP + "momentum.x"][i]
        self.py = data[RP + "momentum.y"][i]
        self.pz = data[RP + "momentum.z"][i]
        self.mass = data[RP + "mass"][i]
        self.charge = data[RP + "charge"][i]
        self.typ = data[RP + "type"][i]
        self.tb = data[RP + "tracks_begin"][i]
        self.te = data[RP + "tracks_end"][i]
        self.cb = data[RP + "clusters_begin"][i]
        self.ce = data[RP + "clusters_end"][i]
        self.clu_cid = data["ReconstructedParticles#0/ReconstructedParticles#0.collectionID"][i]
        self.clu_idx = data["ReconstructedParticles#0/ReconstructedParticles#0.index"][i]
        self.trk_cid = data["ReconstructedParticles#1/ReconstructedParticles#1.collectionID"][i]
        self.trk_idx = data["ReconstructedParticles#1/ReconstructedParticles#1.index"][i]
        self.ele = data["Electron#0/Electron#0.index"][i]
        self.muo = data["Muon#0/Muon#0.index"][i]
        self.pho = data["Photon#0/Photon#0.index"][i]
        self.ts = data[TRK + "trackStates_begin"][i]
        self.d0 = data[TS + "D0"][i]
        self.z0 = data[TS + "Z0"][i]
        self.cov0 = data[TS + "covMatrix[21]"][i]
        self.met_x = data["MissingET/MissingET.momentum.x"][i]
        self.met_y = data["MissingET/MissingET.momentum.y"][i]
        self.assoc_r = data["MCRecoAssociations#0/MCRecoAssociations#0.index"][i]
        self.assoc_m = data["MCRecoAssociations#1/MCRecoAssociations#1.index"][i]


class McRecord:
    """MC particle record of one event with lazy ancestor searches."""

    def __init__(self, pdg, status, mass, px, py, pz, parents):
        self.pdg = pdg
        self.status = status
        self.mass = mass
        self.px, self.py, self.pz = px, py, pz
        self.parents = parents        # list[list[int]]
        self._bhad: dict[int, tuple] = {}
        self._bquark: dict[int, tuple] = {}

    def first_parent(self, idx):
        par = self.parents[idx] if idx < len(self.parents) else []
        return par[0] if par else None

    def four_vector(self, idx):
        p2 = self.px[idx] ** 2 + self.py[idx] ** 2 + self.pz[idx] ** 2
        e = math.sqrt(max(p2 + max(self.mass[idx], 0.0) ** 2, 0.0))
        return e, self.px[idx], self.py[idx], self.pz[idx]

    def _bfs(self, idx, predicate, memo, max_depth=40):
        if idx in memo:
            return memo[idx]
        if idx is None or idx < 0 or idx >= len(self.parents):
            memo[idx] = (None, None)
            return memo[idx]
        seen = {idx}
        frontier = [idx]
        found = None
        depth = 0
        while frontier and found is None and depth < max_depth:
            nxt = []
            for k in frontier:
                for p in self.parents[k]:
                    if p in seen:
                        continue
                    seen.add(p)
                    if predicate(self.pdg[p]):
                        found = p
                        break
                    nxt.append(p)
                if found is not None:
                    break
            frontier = nxt
            depth += 1
        memo[idx] = (found, self.pdg[found] if found is not None else None)
        return memo[idx]

    def nearest_b(self, idx):
        """Nearest b-hadron ancestor as (index, pdg), level order."""
        return self._bfs(idx, is_b_hadron, self._bhad)

    def nearest_b_quark(self, idx):
        """Nearest b-quark ancestor (parton level, e.g. b-jet fragmentation)."""
        return self._bfs(idx, lambda p: abs(int(p)) == 5, self._bquark)


def build_mc_record(data, i) -> McRecord:
    pb = data[MC + "parents_begin"][i]
    pe = data[MC + "parents_end"][i]
    ridx = data["Particle#0/Particle#0.index"][i]
    parents = [ridx[b:e] for b, e in zip(pb, pe)]
    return McRecord(data[MC + "PDG"][i], data[MC + "generatorStatus"][i],
                    data[MC + "mass"][i], data[MC + "momentum.x"][i],
                    data[MC + "momentum.y"][i], data[MC + "momentum.z"][i],
                    parents)


# --------------------------------------------------------------------------
# selection
# --------------------------------------------------------------------------
def charged_iso(ev, idx, cone):
    """Charged momentum and neutral energy in a cone around particle ``idx``."""
    ch = nt = 0.0
    eta0 = eta_of(ev.px[idx], ev.py[idx], ev.pz[idx])
    phi0 = math.atan2(ev.py[idx], ev.px[idx])
    for j in range(len(ev.e)):
        if j == idx:
            continue
        d = delta_r(eta0, phi0, eta_of(ev.px[j], ev.py[j], ev.pz[j]),
                    math.atan2(ev.py[j], ev.px[j]))
        if d >= cone:
            continue
        p = math.sqrt(ev.px[j] ** 2 + ev.py[j] ** 2 + ev.pz[j] ** 2)
        if ev.charge[j] != 0:
            ch += p
        else:
            nt += ev.e[j]
    return ch, nt


def boosted_momenta(particle, parent):
    """Three-momentum of ``particle`` in the rest frame of ``parent``."""
    e_b, bx, by, bz = parent
    p_b = math.sqrt(bx * bx + by * by + bz * bz)
    if p_b <= 0.0 or e_b <= 0.0:
        return np.array(particle[1:], float)
    unit = np.array([bx, by, bz]) / p_b
    par = particle[1] * unit[0] + particle[2] * unit[1] + particle[3] * unit[2]
    m_b = math.sqrt(max(e_b * e_b - p_b * p_b, 0.0))
    ppar = (e_b * par - p_b * particle[0]) / m_b
    return ppar * unit + (np.array(particle[1:], float) - par * unit)


def _diphoton_mass(ea, etaa, phia, eb, etab, phib):
    """Mass of two massless reconstructed photons, not an eta-phi distance."""
    deta = math.sinh(0.5 * (etaa - etab))
    dphi = math.sin(0.5 * (phia - phib))
    return 2.0 * math.sqrt((ea / math.cosh(etaa)) * (eb / math.cosh(etab)) *
                           (deta * deta + dphi * dphi))


def tag_variants(n_same: int, n_other: int) -> dict:
    """Truth-blind b-proxy variants from displaced-track multiplicities."""
    same = bool(n_same >= 1)
    opposite = bool(n_other >= 1)
    return {
        "same": same,
        "opposite": opposite,
        "either": same or opposite,
        "both": same and opposite,
    }


def _attach_pi0_partners(photons):
    """Find the closest same-hemisphere mass for both ends of every photon pair."""
    for p in photons:
        p["mgg"], p["mgg_dist"] = float("nan"), float("inf")
        p["pi0_500"], p["eta_500"] = False, False
    for i, a in enumerate(photons):
        for j in range(i+1, len(photons)):
            b = photons[j]
            if a["hemi"] != b["hemi"]:
                continue
            mgg = _diphoton_mass(a["e"], a["eta"], a["phi"], b["e"], b["eta"], b["phi"])
            if mgg > 0:
                dist = abs(mgg - M_PI0)
                for p in (a, b):
                    if dist < p["mgg_dist"]:
                        p["mgg"], p["mgg_dist"] = mgg, dist
                for tag, (lo, hi) in NEUTRAL_VETO_WINDOWS.items():
                    if lo < mgg < hi:
                        a[tag+"_500"] |= b["e"] >= NEUTRAL_VETO_ENERGY
                        b[tag+"_500"] |= a["e"] >= NEUTRAL_VETO_ENERGY


def analyse_event(ev, mc: McRecord, cfg):
    n = len(ev.e)
    px = np.asarray(ev.px, float)
    py = np.asarray(ev.py, float)
    pz = np.asarray(ev.pz, float)
    p = np.sqrt(px * px + py * py + pz * pz)
    e = np.asarray(ev.e, float)
    q = np.asarray(ev.charge, float)

    # --- visible sums and missing momentum -------------------------------
    sum_px, sum_py, sum_pz = float(px.sum()), float(py.sum()), float(pz.sum())
    sum_e = float(e.sum())
    e_miss = cfg["sqrt_s"] - sum_e
    pmx, pmy, pmz = -sum_px, -sum_py, -sum_pz
    m_miss2 = e_miss * e_miss - (pmx * pmx + pmy * pmy + pmz * pmz)
    # Delphes Merger MissingET is the four-momentum complement of the eFlow
    # particles: MET = -(sum of ReconstructedParticles).  Both sign conventions
    # are measured, never assumed.
    met_pt = float(math.hypot(ev.met_x[0], ev.met_y[0])) if ev.met_x else float("nan")
    met_consistency = (math.hypot(ev.met_x[0] - pmx, ev.met_y[0] - pmy)
                       if ev.met_x else float("nan"))
    met_opposite_sign = (math.hypot(ev.met_x[0] - sum_px,
                                    ev.met_y[0] - sum_py)
                         if ev.met_x else float("nan"))
    met_convention = (math.hypot(ev.met_x[0] + sum_px, ev.met_y[0] + sum_py)
                      if ev.met_x else float("nan"))

    # --- thrust axis and hemispheres ------------------------------------
    thrust, axis = thrust_axis(px, py, pz)
    axn = float(np.linalg.norm(axis))
    if axn > 0:
        axis = axis / axn
    cos = (px * axis[0] + py * axis[1] + pz * axis[2]) / np.maximum(p, 1e-12)
    hemi = np.where(cos < 0.0, 0, 1)

    e_hemi = [float(e[hemi == h].sum()) for h in (0, 1)]
    p_hemi = [(float(px[hemi == h].sum()), float(py[hemi == h].sum()),
               float(pz[hemi == h].sum())) for h in (0, 1)]

    # --- displaced-track b proxy ----------------------------------------
    disp = np.zeros(n, bool)
    n_disp = [0, 0]
    for j in range(n):
        if q[j] == 0 or ev.te[j] <= ev.tb[j]:
            continue
        t = int(ev.trk_idx[ev.tb[j]]) if ev.tb[j] < len(ev.trk_idx) else -1
        if t < 0 or t >= len(ev.ts):
            continue
        st = int(ev.ts[t])
        if st < 0 or st >= len(ev.d0):
            continue
        sig = math.sqrt(max(float(ev.cov0[st][0]), 1e-30))
        if sig <= 0 or p[j] <= 0:
            continue
        if math.hypot(px[j], py[j]) < cfg["displaced_min_pt"]:
            continue
        if abs(float(ev.d0[st])) / sig > cfg["displaced_sig"]:
            disp[j] = True
            n_disp[int(hemi[j])] += 1
    b_score = 0.0
    sigs = []
    for j in np.nonzero(disp)[0]:
        t = int(ev.trk_idx[ev.tb[j]])
        st = int(ev.ts[t])
        sigs.append(abs(float(ev.d0[st])) /
                    math.sqrt(max(float(ev.cov0[st][0]), 1e-30)))
    if sigs:
        b_score = float(sum(sorted(sigs, reverse=True)[:3]))

    # --- lepton candidates ----------------------------------------------
    card_photon = set(int(x) for x in ev.pho)
    leptons = []
    for flavour, coll in ((11, ev.ele), (13, ev.muo)):
        for j in coll:
            j = int(j)
            if j < 0 or j >= n or p[j] < cfg["lepton_min_momentum"]:
                continue
            iso_ch, iso_nt = charged_iso(ev, j, cfg["iso_cone"])
            leptons.append({
                "index": j, "flavour": flavour,
                "charge": int(math.copysign(1, q[j])),
                "e": float(e[j]), "p": float(p[j]),
                "pt": float(math.hypot(px[j], py[j])),
                "eta": eta_of(px[j], py[j], pz[j]),
                "phi": math.atan2(py[j], px[j]),
                "iso_ch": iso_ch, "iso_nt": iso_nt,
                "iso_ratio": iso_ch / float(p[j]) if p[j] > 0 else float("inf"),
                "hemi": int(hemi[j]),
            })
    leptons.sort(key=lambda d: d["index"])

    # --- photon candidates (all eflow photons, looser than the card) ----
    photons = []
    for j in range(n):
        if int(ev.typ[j]) != 22 or e[j] < cfg["photon_min_energy"]:
            continue
        iso_ch, iso_nt = charged_iso(ev, j, cfg["iso_cone"])
        photons.append({
            "index": j, "e": float(e[j]),
            "pt": float(math.hypot(px[j], py[j])),
            "eta": eta_of(px[j], py[j], pz[j]),
            "phi": math.atan2(py[j], px[j]),
            "in_card_id": j in card_photon,
            "iso_ch": iso_ch, "iso_nt": iso_nt,
            "hemi": int(hemi[j]),
        })
    photons.sort(key=lambda d: d["index"])

    _attach_pi0_partners(photons)

    # --- candidate pairs ------------------------------------------------
    rows = []
    for lep in leptons:
        for ph in photons:
            li, gi = lep["index"], ph["index"]
            axis_hemi = axis if lep["hemi"] == 1 else -axis
            visible = (float(e[li] + e[gi]),
                       float(px[li] + px[gi]),
                       float(py[li] + py[gi]),
                       float(pz[li] + pz[gi]))
            qvx, qvy, qvz = visible[1], visible[2], visible[3]
            qe = visible[0]
            m_vis2 = qe * qe - (qvx * qvx + qvy * qvy + qvz * qvz)
            m_vis = math.sqrt(m_vis2) if m_vis2 > 0 else 0.0
            pt_vis = math.hypot(qvx, qvy)
            a_par = qvx * axis_hemi[0] + qvy * axis_hemi[1] + qvz * axis_hemi[2]
            qt_axis = math.sqrt(max(qe * qe - m_vis2 - a_par * a_par, 0.0)) \
                if m_vis2 >= 0 else 0.0
            m_corr = shared_corrected_mass(visible, tuple(axis_hemi))
            try:
                sols = massless_solutions(visible, tuple(axis_hemi), cfg["m_b"])
            except ValueError:
                sols = ()

            eg_vals, el_vals, cos_vals, b_mom = [], [], [], []
            for sol in sols:
                e_b, bx, by, bz = sol
                p_b = math.sqrt(bx * bx + by * by + bz * bz)
                b_mom.append(p_b)
                eg_vals.append(rest_energy(
                    (e[gi], px[gi], py[gi], pz[gi]), sol))
                el_vals.append(rest_energy(
                    (e[li], px[li], py[li], pz[li]), sol))
                v_l = boosted_momenta((e[li], px[li], py[li], pz[li]), sol)
                v_g = boosted_momenta((e[gi], px[gi], py[gi], pz[gi]), sol)
                nl, ng = np.linalg.norm(v_l), np.linalg.norm(v_g)
                cos_vals.append(float(np.dot(v_l, v_g) / (nl * ng))
                                if nl > 0 and ng > 0 else float("nan"))
            eg_max = max(eg_vals) if eg_vals else float("nan")
            eg_min = min(eg_vals) if eg_vals else float("nan")
            el_max = max(el_vals) if el_vals else float("nan")
            cos_star = cos_vals[int(np.argmax(eg_vals))] if eg_vals else float("nan")
            pass_eg = bool(len(sols) > 1 and min(eg_vals) > cfg["egamma_star_min"])
            pass_eg_any = bool(eg_vals and eg_max > cfg["egamma_star_min"])

            n_disp_hemi = n_disp[lep["hemi"]]
            n_disp_other = n_disp[1 - lep["hemi"]]
            e_miss_hemi = cfg["sqrt_s"] / 2.0 - e_hemi[lep["hemi"]]
            p_miss_axis = pmx * axis_hemi[0] + pmy * axis_hemi[1] + \
                pmz * axis_hemi[2]

            same_hemi = lep["hemi"] == ph["hemi"]
            pass_same = bool(same_hemi)
            tags = tag_variants(n_disp_hemi, n_disp_other)
            pass_b = tags["same"]
            pass_mvis = bool(0.5 < m_vis < cfg["mvis_max"])
            pass_mcorr = bool(m_corr > cfg["mcorr_min"])
            pass_pi0 = bool(ph["mgg_dist"] > cfg["pi0_window"])
            pass_iso = bool(lep["iso_ratio"] < cfg["iso_max"])
            pass_other = pass_same and pass_eg and pass_mvis and \
                pass_mcorr and pass_pi0 and pass_iso
            pass_all = pass_other and pass_b
            pass_all_opposite = pass_other and tags["opposite"]
            pass_all_either = pass_other and tags["either"]
            pass_all_both = pass_other and tags["both"]

            rows.append({
                "event_entry": ev.entry,
                "lepton_rp_index": li, "lepton_flavour": lep["flavour"],
                "lepton_charge": lep["charge"], "lepton_e": lep["e"],
                "lepton_p": lep["p"], "lepton_pt": lep["pt"],
                "lepton_eta": lep["eta"], "lepton_phi": lep["phi"],
                "lepton_iso_charged": lep["iso_ch"],
                "lepton_iso_neutral": lep["iso_nt"],
                "photon_rp_index": gi, "photon_e": ph["e"],
                "photon_pt": ph["pt"], "photon_eta": ph["eta"],
                "photon_phi": ph["phi"],
                "photon_in_card_id": int(ph["in_card_id"]),
                "photon_dr_lepton": delta_r(lep["eta"], lep["phi"],
                                            ph["eta"], ph["phi"]),
                "photon_mgg_min": ph["mgg"],
                "photon_mgg_pi0_distance": (ph["mgg_dist"]
                                            if math.isfinite(ph["mgg_dist"]) else None),
                "lepton_hemi": lep["hemi"], "photon_hemi": ph["hemi"],
                "same_hemisphere": int(same_hemi), "hemi": lep["hemi"],
                "m_vis": m_vis, "pt_vis": pt_vis, "qt_axis": qt_axis,
                "m_corr": m_corr,
                "hybrid_n_roots": len(sols),
                "hybrid_b_momentum_max": max(b_mom) if b_mom else float("nan"),
                "hybrid_b_momentum_min": min(b_mom) if b_mom else float("nan"),
                "e_gamma_star_max": eg_max, "e_gamma_star_min": eg_min,
                "e_gamma_star_ambiguity": (eg_max - eg_min) if eg_vals else float("nan"),
                "e_lepton_star_max": el_max,
                "cos_theta_star_lgamma": cos_star,
                "e_miss_hemi": e_miss_hemi,
                "p_miss_axis_hemi": p_miss_axis,
                "e_miss_event": e_miss, "m_miss2_event": m_miss2,
                "n_disp_hemi": n_disp_hemi, "n_disp_other": n_disp_other,
                "pass_same_hemi": int(pass_same), "pass_b_proxy": int(pass_b),
                "pass_b_proxy_same_hemi": int(tags["same"]),
                "pass_b_proxy_opposite_hemi": int(tags["opposite"]),
                "pass_b_proxy_either_hemi": int(tags["either"]),
                "pass_b_proxy_both_hemi": int(tags["both"]),
                "pass_egstar": int(pass_eg), "pass_egstar_any": int(pass_eg_any),
                "pass_mvis": int(pass_mvis), "pass_mcorr": int(pass_mcorr),
                "pass_pi0veto": int(pass_pi0), "pass_iso": int(pass_iso),
                "tag_pi0_500": int(ph["pi0_500"]), "tag_eta_500": int(ph["eta_500"]),
                "pass_neutral_veto_500": int(not (ph["pi0_500"] or ph["eta_500"])),
                "pass_all": int(pass_all),
                "pass_all_opposite_hemi_tag": int(pass_all_opposite),
                "pass_all_either_hemi_tag": int(pass_all_either),
                "pass_all_both_hemi_tag": int(pass_all_both),
                "_lep_index": li, "_ph_index": gi,
            })

    assoc = {}
    for r, m in zip(ev.assoc_r, ev.assoc_m):
        assoc.setdefault(int(r), int(m))
    for k, row in enumerate(rows):
        row["candidate_slot"] = k
        row["candidates_in_event"] = len(rows)
        _attach_ancestry(row, mc, assoc)

    facts = {
        "event_entry": ev.entry, "n_rp": n,
        "n_charged": int(np.sum(q != 0)), "n_neutral": int(np.sum(q == 0)),
        "n_eflow_photon": int(np.sum(np.asarray(ev.typ) == 22)),
        "n_lep_card": len(ev.ele) + len(ev.muo),
        "n_lep_loose": len(leptons), "n_photon_loose": len(photons),
        "n_pairs": len(rows),
        "e_vis": sum_e, "px_vis": sum_px, "py_vis": sum_py, "pz_vis": sum_pz,
        "e_miss": e_miss, "px_miss": pmx, "py_miss": pmy, "pz_miss": pmz,
        "m_miss2": m_miss2, "met_delphes_pt": met_pt,
        "met_consistency": met_consistency, "met_convention": met_convention,
        "met_opposite_sign": met_opposite_sign,
        "thrust": thrust, "thrust_x": float(axis[0]),
        "thrust_y": float(axis[1]), "thrust_z": float(axis[2]),
        "e_hemi0": e_hemi[0], "e_hemi1": e_hemi[1],
        "px_hemi0": p_hemi[0][0], "py_hemi0": p_hemi[0][1],
        "pz_hemi0": p_hemi[0][2],
        "px_hemi1": p_hemi[1][0], "py_hemi1": p_hemi[1][1],
        "pz_hemi1": p_hemi[1][2],
        "n_disp_hemi0": n_disp[0], "n_disp_hemi1": n_disp[1],
        "b_proxy_score": b_score, "n_disp_tracks": int(disp.sum()),
    }
    diag = {"disp": disp, "hemi": hemi, "p": p, "q": q, "axis": axis}
    return facts, rows, diag



def _attach_ancestry(row, mc: McRecord, assoc):
    """Attach truth labels (never used by the selection)."""
    li, gi = row["_lep_index"], row["_ph_index"]
    ml, mg = assoc.get(li), assoc.get(gi)
    for prefix, m in (("mc_lepton", ml), ("mc_photon", mg)):
        row[f"{prefix}_assoc"] = int(m is not None)
        row[f"{prefix}_pdg"] = int(mc.pdg[m]) if m is not None else None
        row[f"{prefix}_has_b_ancestor"] = 0
        row[f"{prefix}_has_b_quark_ancestor"] = 0
        row[f"{prefix}_b_ancestor_pdg"] = None
        row[f"{prefix}_b_ancestor_index"] = None
    lep_origin = ph_origin = "no_association"
    lep_b = ph_b = None
    lep_bq = ph_bq = False
    if ml is not None:
        lep_b, bpdg = mc.nearest_b(ml)
        lep_bq = mc.nearest_b_quark(ml)[0] is not None
        row["mc_lepton_has_b_ancestor"] = int(lep_b is not None)
        row["mc_lepton_has_b_quark_ancestor"] = int(lep_bq)
        row["mc_lepton_b_ancestor_pdg"] = int(bpdg) if bpdg is not None else None
        row["mc_lepton_b_ancestor_index"] = lep_b
        par = mc.first_parent(ml)
        lep_origin = classify_lepton(mc.pdg[ml],
                                     mc.pdg[par] if par is not None else None)
    if mg is not None:
        ph_b, bpdg = mc.nearest_b(mg)
        ph_bq = mc.nearest_b_quark(mg)[0] is not None
        row["mc_photon_has_b_ancestor"] = int(ph_b is not None)
        row["mc_photon_has_b_quark_ancestor"] = int(ph_bq)
        row["mc_photon_b_ancestor_pdg"] = int(bpdg) if bpdg is not None else None
        row["mc_photon_b_ancestor_index"] = ph_b
        par = mc.first_parent(mg)
        ph_origin = classify_photon(mc.pdg[mg],
                                    mc.pdg[par] if par is not None else None,
                                    mc.status[par] if par is not None else None)
    row["mc_lepton_origin"] = lep_origin
    row["mc_photon_origin"] = ph_origin
    row["mc_same_b_ancestor"] = (int(lep_b == ph_b)
                                 if lep_b is not None and ph_b is not None
                                 else None)
    row["mc_pair_class"] = pair_class(ml is not None, mg is not None,
                                      lep_origin, ph_origin, lep_b, ph_b,
                                      lep_bq, ph_bq)


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------
def load_block(path: Path, first: int, max_events: int):
    f = uproot.open(path)
    cycles = {}
    for key in f.keys():
        if key.split(";")[0] == "events":
            cycles[key] = f[key].num_entries
    t = f["events"]
    stop = min(t.num_entries, first + max_events)
    data = {}
    for b in BRANCHES:
        data[b] = ak.to_list(t[b].array(entry_start=first, entry_stop=stop,
                                       library="ak"))
    md = f["podio_metadata"]
    names = ak.to_list(md["events___idTable/m_names"].array(library="ak"))[0]
    values = ak.to_list(md["events___idTable/m_collectionIDs"].array(library="ak"))[0]
    ids = {str(nm): int(val) for nm, val in zip(names, values)}
    version = [int(ak.to_list(md[f"PodioBuildVersion/{k}"].array(library="ak"))[0])
               for k in ("major", "minor", "patch")]
    return t, cycles, data, ids, version, stop


def validate_collections(ids: dict) -> None:
    expected = {"EFlowTrack": 6, "Particle": 8, "EFlowPhoton": 12,
                "EFlowNeutralHadron": 13, "ReconstructedParticles": 15}
    bad = {k: (ids.get(k), v) for k, v in expected.items() if ids.get(k) != v}
    if bad:
        raise SystemExit(f"unexpected collection id table: {bad}; ids={ids}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", default=None,
                    help="ROOT file or glob; default: first file of the pilot config")
    ap.add_argument("--entry-index", type=int, default=0,
                    help="index of the sorted glob entry to process")
    ap.add_argument("--first-event", type=int, default=0)
    ap.add_argument("--max-events", type=int, default=1000)
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT))
    ap.add_argument("--tag", default="default",
                    help="label recorded in the manifest (does not change the path)")
    ap.add_argument("--sqrt-s", type=float, default=SQRT_S_Z)
    ap.add_argument("--m-b", type=float, default=M_B_PLUS)
    ap.add_argument("--photon-min-energy", type=float, default=PHOTON_MIN_ENERGY)
    ap.add_argument("--lepton-min-momentum", type=float, default=LEPTON_MIN_MOMENTUM)
    ap.add_argument("--displaced-sig", type=float, default=DISPLACED_SIG)
    ap.add_argument("--pi0-window", type=float, default=PI0_WINDOW)
    ap.add_argument("--iso-cone", type=float, default=ISO_CONE)
    ap.add_argument("--iso-max", type=float, default=ISO_MAX)
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--list-files", action="store_true")
    args = ap.parse_args(argv)
    if args.photon_min_energy > NEUTRAL_VETO_ENERGY:
        ap.error("the photon candidate pool must include all 500 MeV veto partners")

    spec = args.input or config_glob(DEFAULT_CONFIG)
    paths = resolve_input(spec, args.entry_index)
    if args.list_files:
        for pth in paths:
            print(pth)
        return 0
    path = paths[args.entry_index]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cfg = {
        "sqrt_s": args.sqrt_s, "m_b": args.m_b,
        "photon_min_energy": args.photon_min_energy,
        "lepton_min_momentum": args.lepton_min_momentum,
        "displaced_sig": args.displaced_sig,
        "displaced_min_pt": DISPLACED_MIN_PT,
        "pi0_window": args.pi0_window, "iso_cone": args.iso_cone,
        "pi0_partner_policy": INVARIANT_MASS_POLICY,
        "neutral_veto_500": {"partner_min_energy_gev": NEUTRAL_VETO_ENERGY, "windows_gev": NEUTRAL_VETO_WINDOWS},
        "iso_max": args.iso_max, "egamma_star_min": EGAMMA_STAR_MIN,
        "mvis_max": MVIS_MAX, "mcorr_min": MCORR_MIN,
    }
    if args.max_events <= 0:
        raise SystemExit("--max-events must be positive")
    if args.max_events > 1000:
        print(f"WARNING: {args.max_events} events requested; pilot default is 1000",
              file=sys.stderr)

    t, cycles, data, ids, podio_version, stop = load_block(
        path, args.first_event, args.max_events)
    validate_collections(ids)
    n_ev = stop - args.first_event
    print(f"file {path} ({path.stat().st_size / 1e6:.0f} MB), "
          f"tree events cycles={cycles}, entries={t.num_entries}, "
          f"reading [{args.first_event}, {stop}) = {n_ev} events", flush=True)

    rows_ev, rows_c = [], []
    disp_truth = {"pass_b": 0, "pass_nonb": 0, "fail_b": 0, "fail_nonb": 0}
    closure_e, closure_p = [], []
    axis_dtheta, mcorr_dm, eg_reco_minus_truth_max = [], [], []
    eg_reco_minus_truth_min, eg_ambiguity = [], []
    mcorr_direction_cost, eg_direction_cost_max, eg_direction_cost_min = [], [], []
    t0 = _dt.datetime.now(_dt.timezone.utc)
    for i in range(n_ev):
        ev = Event(args.first_event + i, data, i)
        mc = build_mc_record(data, i)
        facts, rows, diag = analyse_event(ev, mc, cfg)
        facts["input_file"] = path.name
        for r in rows:
            r["input_file"] = path.name
        rows_ev.append(facts)
        rows_c.extend(rows)

        # validation only: never fed back into the selection
        assoc = {}
        for r, m in zip(ev.assoc_r, ev.assoc_m):
            assoc.setdefault(int(r), int(m))
        for j in np.nonzero(diag["q"] != 0)[0]:
            m = assoc.get(int(j))
            if m is None:
                continue
            key = ("pass_" if diag["disp"][j] else "fail_") + \
                  ("b" if mc.nearest_b(m)[0] is not None else "nonb")
            disp_truth[key] += 1
        nu_e = nu_px = nu_py = nu_pz = 0.0
        for k, pdg in enumerate(mc.pdg):
            if abs(int(pdg)) not in (12, 14, 16) or mc.status[k] != 1:
                continue
            e_nu, px_nu, py_nu, pz_nu = mc.four_vector(k)
            nu_e += e_nu
            nu_px += px_nu
            nu_py += py_nu
            nu_pz += pz_nu
        closure_e.append(facts["e_miss"] - nu_e)
        closure_p.append(math.hypot(facts["px_miss"] - nu_px,
                                    facts["py_miss"] - nu_py))
        for r in rows:
            if r["mc_same_b_ancestor"] != 1:
                continue
            bidx = r["mc_lepton_b_ancestor_index"]
            b4 = mc.four_vector(bidx)
            pb = math.sqrt(b4[1] ** 2 + b4[2] ** 2 + b4[3] ** 2)
            if pb <= 0:
                continue
            ax = diag["axis"] if r["hemi"] == 1 else -diag["axis"]
            c = (b4[1] * ax[0] + b4[2] * ax[1] + b4[3] * ax[2]) / pb
            axis_dtheta.append(math.acos(max(-1.0, min(1.0, c))))
            mcorr_dm.append(r["m_corr"] - float(mc.mass[bidx]))
            gi = r["photon_rp_index"]
            li = r["lepton_rp_index"]
            visible = (r["lepton_e"] + r["photon_e"],
                       ev.px[li] + ev.px[gi], ev.py[li] + ev.py[gi],
                       ev.pz[li] + ev.pz[gi])
            unit_b = (b4[1] / pb, b4[2] / pb, b4[3] / pb)
            mcorr_direction_cost.append(
                r["m_corr"] - shared_corrected_mass(visible, unit_b))
            try:
                sols_true = massless_solutions(visible, unit_b, cfg["m_b"])
            except ValueError:
                sols_true = ()
            if sols_true and math.isfinite(r["e_gamma_star_max"]):
                eg_true = [rest_energy((r["photon_e"], ev.px[gi],
                                        ev.py[gi], ev.pz[gi]), sol)
                           for sol in sols_true]
                eg_direction_cost_max.append(r["e_gamma_star_max"] - max(eg_true))
                eg_direction_cost_min.append(r["e_gamma_star_min"] - min(eg_true))
            eg_truth = rest_energy((r["photon_e"],
                                    ev.px[r["photon_rp_index"]],
                                    ev.py[r["photon_rp_index"]],
                                    ev.pz[r["photon_rp_index"]]), b4)
            if math.isfinite(r["e_gamma_star_max"]):
                eg_reco_minus_truth_max.append(r["e_gamma_star_max"] - eg_truth)
                eg_reco_minus_truth_min.append(r["e_gamma_star_min"] - eg_truth)
                eg_ambiguity.append(r["e_gamma_star_ambiguity"])

    elapsed = (_dt.datetime.now(_dt.timezone.utc) - t0).total_seconds()
    print(f"processed {n_ev} events in {elapsed:.1f} s, "
          f"{len(rows_ev)} event rows, {len(rows_c)} candidate pairs", flush=True)

    manifest, cut_ev, cut_cand, composition = summarise(
        path, args, cfg, t, cycles, ids, podio_version, rows_ev, rows_c,
        disp_truth, closure_e, closure_p, axis_dtheta, mcorr_dm,
        eg_reco_minus_truth_max, eg_reco_minus_truth_min, eg_ambiguity,
        mcorr_direction_cost, eg_direction_cost_max, eg_direction_cost_min,
        elapsed)
    write_outputs(out, manifest, rows_ev, rows_c, cut_ev, cut_cand,
                  composition, args)
    print(f"wrote {out}")
    return 0


def _stats(values):
    vals = [v for v in values if v is not None and math.isfinite(v)]
    if not vals:
        return {"n": 0}
    a = np.asarray(vals, float)
    return {"n": int(a.size), "median": float(np.median(a)),
            "q16": float(np.percentile(a, 16)),
            "q84": float(np.percentile(a, 84)),
            "p05": float(np.percentile(a, 5)),
            "p95": float(np.percentile(a, 95))}


def _cutflow_event(rows_ev, rows_c):
    n = len(rows_ev)
    rows = [
        {"step": 0, "selection": "input events in file (entries)",
         "n_pass": None, "n_pass_alone": None,
         "eff_conditional": None, "eff_cumulative": None},
        {"step": 1, "selection": "processed events (denominator)",
         "n_pass": n, "n_pass_alone": None,
         "eff_conditional": None, "eff_cumulative": 1.0 if n else None},
    ]
    prev = n
    surv = list(rows_ev)
    for step, (name, field) in enumerate(EVENT_CUTS, start=2):
        surv = [r for r in surv if (r[field] or 0) >= 1]
        rows.append({"step": step, "selection": name,
                     "n_pass": len(surv), "n_pass_alone": len(surv),
                     "denominator": "previous row (nested object count)",
                     "eff_conditional": len(surv) / prev if prev else None,
                     "eff_cumulative": len(surv) / n if n else None})
        prev = len(surv)
    surv = list(rows_c)
    for k, (name, flag) in enumerate(CAND_CUTS):
        surv = [r for r in surv if r[flag]]
        evs = len({r["event_entry"] for r in surv})
        alone = len({r["event_entry"] for r in rows_c if r[flag]})
        rows.append({"step": 100 + k + 1,
                     "selection": f"event has >=1 pair passing {name} "
                                  "(cumulative)",
                     "n_pass": evs, "n_pass_alone": alone,
                     "denominator": "processed events (full denominator); "
                                    "conditional vs previous row",
                     "eff_conditional": evs / prev if prev else None,
                     "eff_cumulative": evs / n if n else None,
                     "n_pairs_after": len(surv)})
        prev = evs
    return rows


def _cutflow_candidate(rows_c):
    n = len(rows_c)
    rows = [{"step": 0, "selection": "all loose lepton-photon pairs",
             "n_pass": n, "eff_conditional": None, "eff_cumulative": 1.0,
             "n_pass_alone": None}]
    surv = rows_c
    prev = n
    for k, (name, flag) in enumerate(CAND_CUTS):
        alone = sum(1 for r in rows_c if r[flag])
        surv = [r for r in surv if r[flag]]
        rows.append({"step": k + 1, "selection": name, "n_pass": len(surv),
                     "denominator": "previous row (nested pairs)",
                     "eff_conditional": len(surv) / prev if prev else None,
                     "eff_cumulative": len(surv) / n if n else None,
                     "n_pass_alone": alone})
        prev = len(surv)
    return rows


def _composition(rows_c, label):
    """Class composition on two explicit bases.

    ``events`` counts every event once (event-level uncertainty), ``pairs`` is
    descriptive only because pairs inside one event share the same event.
    """
    total_pairs = len(rows_c)
    total_events = len({r["event_entry"] for r in rows_c})
    out = []
    if not total_events:
        return out
    classes = {}
    for r in rows_c:
        classes.setdefault(r["mc_pair_class"], []).append(r)
    for c, rs in sorted(classes.items(), key=lambda kv: -len(kv[1])):
        n_evt = len({r["event_entry"] for r in rs})
        lo_e, hi_e = wilson_interval(n_evt, total_events)
        lo_p, hi_p = wilson_interval(len(rs), total_pairs)
        out.append({"set": label, "basis": "events", "mc_pair_class": c,
                    "n_pairs": len(rs), "n_events": n_evt,
                    "denominator_n": total_events,
                    "fraction": n_evt / total_events,
                    "wilson68_low": lo_e, "wilson68_high": hi_e,
                    "interval": "event-level Wilson 68% (unique events)"})
        out.append({"set": label, "basis": "pairs_descriptive",
                    "mc_pair_class": c, "n_pairs": len(rs),
                    "n_events": n_evt, "denominator_n": total_pairs,
                    "fraction": len(rs) / total_pairs,
                    "wilson68_low": lo_p, "wilson68_high": hi_p,
                    "interval": "descriptive only: pairs share events"})
    return out


def summarise(path, args, cfg, t, cycles, ids, podio_version, rows_ev, rows_c,
              disp_truth, closure_e, closure_p, axis_dtheta, mcorr_dm,
              eg_max_diff, eg_min_diff, eg_ambiguity, mcorr_dir_cost,
              eg_dir_max, eg_dir_min, elapsed):
    n_ev = len(rows_ev)
    selected = [r for r in rows_c if r["pass_all"]]
    cut_ev = _cutflow_event(rows_ev, rows_c)
    cut_ev[0]["n_pass"] = t.num_entries
    cut_cand = _cutflow_candidate(rows_c)
    composition = (_composition(rows_c, "all_loose_pairs") +
                   _composition([r for r in rows_c if r["pass_same_hemi"]],
                                "same_hemisphere") +
                   _composition(selected, "selected"))
    n_disp = sum(disp_truth.values())
    # root-select independence: same other cuts, both vs any solution
    other = [r for r in rows_c if r["pass_same_hemi"] and r["pass_b_proxy"] and
             r["pass_mvis"] and r["pass_mcorr"] and r["pass_pi0veto"] and
             r["pass_iso"]]
    variants = {
        "note": "same pairs and cuts except the E*(gamma) root requirement; "
                "no solution is preferred anywhere",
        "both_roots_gt_1gev": {
            "pairs": sum(1 for r in other if r["pass_egstar"]),
            "events": len({r["event_entry"] for r in other if r["pass_egstar"]}),
            "n_events_with_candidate": len({r["event_entry"] for r in other})},
        "any_root_gt_1gev": {
            "pairs": sum(1 for r in other if r["pass_egstar_any"]),
            "events": len({r["event_entry"] for r in other
                           if r["pass_egstar_any"]}),
            "n_events_with_candidate": len({r["event_entry"] for r in other})},
        "n_roots": {str(k): sum(1 for r in rows_c if r["hybrid_n_roots"] == k)
                    for k in (0, 1, 2)},
    }
    manifest = {
        "study": "bplus_lnugamma_central_loose_pilot",
        "run_tag": args.tag,
        "generated_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(),
        "command": " ".join([Path(sys.argv[0]).name] + sys.argv[1:]),
        "code": {"path": str(Path(__file__).resolve()),
                 "sha256": sha256_of(Path(__file__).resolve())},
        "git": git_revision(),
        "input": {
            "path": str(path.resolve()),
            "size_bytes": path.stat().st_size,
            "mtime_utc": _dt.datetime.fromtimestamp(
                path.stat().st_mtime, _dt.timezone.utc).isoformat(),
            "access": "EOS FUSE mount /eos/experiment (no xrdcp copy)",
            "tree_cycles": cycles,
            "tree_used": "events (highest cycle)",
            "num_entries": int(t.num_entries),
            "entry_start": args.first_event,
            "entry_stop": args.first_event + n_ev,
            "events_read": n_ev,
        },
        "podio": {"version": podio_version, "collection_ids": ids},
        "branches_read": BRANCHES,
        "configuration": cfg,
        "semantics": {
            "lepton": "Electron/Muon subset of ReconstructedParticles, "
                      "p >= lepton_min_momentum (the card identification "
                      "turn-on is E >= 2 GeV; it constrains leptons only)",
            "photon": "ReconstructedParticles with type == 22 (EFlowPhoton "
                      "cluster), lab E >= photon_min_energy; the card Photon "
                      "subset is kept as a flag, not required",
            "missing_momentum": "p_miss = -sum(p_vis), "
                                "E_miss = sqrt(s) - sum(E_vis)",
            "corrected_mass": "unsigned minimum parent mass from "
                              "kinematics.corrected_mass for the hemisphere "
                              "direction; no mass hypothesis is selected and "
                              "this is not a signed LHCb-style corrected mass",
            "hybrid": "kinematics.massless_solutions with the hemisphere "
                      "direction and m(B); both solutions kept, never selected",
            "egamma_star": "kinematics.rest_energy of the photon in each "
                           "solution; the cut requires BOTH solutions above "
                           "the generator fiducial, the optimistic any-root "
                           "count is reported separately",
            "b_proxy": "charged tracks with |d0|/sigma(d0) > displaced_sig "
                       "and pT > displaced_min_pt GeV, per thrust hemisphere; "
                       "origin used as PV proxy (no vertex collection in file)",
            "candidate_cuts": [n for n, _ in CAND_CUTS],
        },
        "counts": {
            "events": n_ev,
            "events_with_pair": len({r["event_entry"] for r in rows_c}),
            "pairs": len(rows_c),
            "pairs_pass_all": len(selected),
            "events_pass_all": len({r["event_entry"] for r in selected}),
            "leptons": sum(r["n_lep_loose"] for r in rows_ev),
            "photons": sum(r["n_photon_loose"] for r in rows_ev),
        },
        "hypothesis_variants": variants,
        "validation": {
            "met": {
                "convention": "Delphes Merger MissingET = -(sum of "
                              "ReconstructedParticles momentum) = p_miss",
                "consistency_definition": "|MET_vector - p_miss| same sign",
                "consistency": _stats([r["met_consistency"] for r in rows_ev]),
                "convention_test": _stats([r["met_convention"] for r in rows_ev]),
                "opposite_sign_hypothesis": _stats(
                    [r["met_opposite_sign"] for r in rows_ev]),
                "note": "MET = -sum(p_vis) is established, not assumed: "
                        "|MET + sum p| is zero while the opposite sign "
                        "assignment |MET - sum p| is 2|p_vis|; both are "
                        "reported so the convention can be checked",
            },
            "missing_energy_vs_generator_neutrinos": {
                **_stats(closure_e),
                "definition": "(sqrt(s) - sum E_vis) - sum E_neutrino",
                "missing_pt_diff_median": _stats(closure_p).get("median"),
                "note": "truth neutrinos used for this check only",
            },
            "displaced_track_purity_vs_b_ancestry": {
                k: {"n": v, "fraction": v / n_disp if n_disp else 0.0}
                for k, v in disp_truth.items()},
            "hemisphere_direction_vs_true_B": {
                **_stats(axis_dtheta),
                "definition": "angle between hemisphere axis and true B "
                              "momentum for pairs whose lepton and photon "
                              "share one b-hadron ancestor (truth-labelled)",
            },
            "m_corr_minus_true_B_mass": {
                **_stats(mcorr_dm),
                "definition": "unsigned m_corr minus the true b-hadron mass "
                              "for same-b pairs with the hemisphere "
                              "direction; the visible system of these pairs "
                              "is incomplete (other B daughters are not in it), "
                              "so this is NOT a signal-topology resolution",
            },
            "direction_proxy_cost": {
                "m_corr_axis_minus_true_direction": _stats(mcorr_dir_cost),
                "egstar_max_axis_minus_true_direction": _stats(eg_dir_max),
                "egstar_min_axis_minus_true_direction": _stats(eg_dir_min),
                "definition": "same-b pairs evaluated twice on the same "
                              "visible system, once with the thrust-hemisphere "
                              "direction and once with the true B direction; "
                              "the difference isolates the direction proxy "
                              "from the incomplete-visible-system bias",
            },
            "egstar_reco_minus_truth": {
                "max_root": _stats(eg_max_diff),
                "min_root": _stats(eg_min_diff),
                "root_ambiguity": _stats(eg_ambiguity),
                "definition": "reconstructed E*(gamma) minus the true "
                              "rest-frame E*(gamma) from the true B "
                              "four-vector, same-b pairs only",
            },
        },
        "cap": {"max_events_requested": args.max_events,
                "pilot_bounded": bool(args.max_events <= 1000)},
        "runtime_seconds": elapsed,
        "event_cutflow": cut_ev,
        "candidate_cutflow": cut_cand,
        "composition": composition,
    }
    return manifest, cut_ev, cut_cand, composition


def write_outputs(out: Path, manifest, rows_ev, rows_c, cut_ev, cut_cand,
                  composition, args):
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=1)
        fh.write("\n")
    with open(out / "summary.json", "w") as fh:
        json.dump({"manifest": manifest, "composition": composition}, fh, indent=1)
        fh.write("\n")

    with open(out / "events.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=EVENT_FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in rows_ev:
            w.writerow({k: _f(r.get(k)) for k in EVENT_FIELDS})

    with open(out / "candidates.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CAND_FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in rows_c:
            w.writerow({k: _f(r.get(k)) for k in CAND_FIELDS})

    for name, rows, fields in (
            ("cutflow_event.csv", cut_ev,
             ["step", "selection", "n_pass", "n_pass_alone", "denominator",
              "eff_conditional", "eff_cumulative", "n_pairs_after"]),
            ("cutflow_candidate.csv", cut_cand,
             ["step", "selection", "n_pass", "n_pass_alone", "denominator",
              "eff_conditional", "eff_cumulative"]),
            ("composition.csv", composition,
             ["set", "basis", "mc_pair_class", "n_pairs", "n_events",
              "denominator_n", "fraction", "wilson68_low", "wilson68_high",
              "interval"])):
        with open(out / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow({k: _f(r.get(k)) for k in fields})

    (out / "note.md").write_text(_note(manifest, composition))
    if not args.no_plots:
        try:
            _plots(out, rows_ev, rows_c, composition)
        except Exception as exc:  # plotting must never lose the measurements
            print(f"WARNING: plots skipped: {exc}", file=sys.stderr)


def _fmt_stat(d, key, spec=".2f", scale=1.0):
    """Format a possibly absent summary statistic as n/a, never crash."""
    value = d.get(key)
    if value is None:
        return "n/a"
    return format(scale * float(value), spec)


def _note(manifest, composition):
    c = manifest["counts"]
    inp = manifest["input"]
    v = manifest["validation"]
    loose = [r for r in composition
             if r["set"] == "all_loose_pairs" and r["basis"] == "events"]
    sel = [r for r in composition
           if r["set"] == "selected" and r["basis"] == "events"]
    lines = [
        "# B+ -> l+ nu gamma: loose central Z->bb pilot",
        "",
        f"Generated {manifest['generated_utc']} by `{manifest['command']}`.",
        "",
        "## Question",
        "Can one official central Winter2023 IDEA `Z->bb` EDM4hep file be read "
        "directly (uproot) into a reproducible inventory of loose visible "
        "lepton+photon candidates with a reco-only missing momentum, a "
        "hemisphere b-proxy and cutflows?",
        "",
        "## Input (verified)",
        f"- `{inp['path']}`",
        f"- {inp['size_bytes'] / 1e6:.0f} MB, mtime {inp['mtime_utc']}",
        f"- tree `events`, cycles {inp['tree_cycles']}, entries {inp['num_entries']}",
        f"- events read: {inp['events_read']} "
        f"([{inp['entry_start']}, {inp['entry_stop']}))",
        f"- podio {'.'.join(map(str, manifest['podio']['version']))}, "
        "collection ids verified against the expected layout",
        "",
        "## Counts",
        f"- {c['events']} events, {c['pairs']} loose lepton-photon pairs",
        f"- {c['leptons']} loose leptons, {c['photons']} loose photons",
        f"- {c['pairs_pass_all']} pairs in {c['events_pass_all']} events pass "
        "the cumulative loose selection",
        "",
        "## Event cutflow (denominator: processed events)",
    ]
    for r in manifest["event_cutflow"]:
        cum = "" if r["eff_cumulative"] is None else f"{100 * r['eff_cumulative']:.1f}%"
        lines.append(f"- {r['selection']}: {r['n_pass']} ({cum})")
    lines += ["", "## Candidate cutflow (denominator: all loose pairs)"]
    for r in manifest["candidate_cutflow"]:
        cond = "" if r["eff_conditional"] is None else \
            f" cond={100 * r['eff_conditional']:.1f}%"
        lines.append(f"- {r['selection']}: {r['n_pass']} "
                     f"({100 * (r['eff_cumulative'] or 0):.1f}% cumulative{cond})")
    lines += [
        "",
        "## E*(gamma) root requirement (no solution preferred)",
        f"- both roots > 1 GeV: {manifest['hypothesis_variants']['both_roots_gt_1gev']}",
        f"- any root > 1 GeV: {manifest['hypothesis_variants']['any_root_gt_1gev']}",
        "",
        "## Composition of all loose pairs (pilot, not a rate)",
        "",
        "| ancestry class | pairs | unique events | event fraction | 68% interval |",
        "|---|---|---|---|---|",
    ]
    for r in loose:
        lines.append(f"| {r['mc_pair_class']} | {r['n_pairs']} | {r['n_events']} "
                     f"| {100 * r['fraction']:.1f}% | "
                     f"[{100 * r['wilson68_low']:.1f}, "
                     f"{100 * r['wilson68_high']:.1f}]% |")
    lines += [
        "",
        "## Composition of the selected pairs (pilot, not a rate)",
        "",
        "Event-level fractions use unique events; pair fractions are "
        "descriptive because pairs in one event are correlated.",
        "",
        "| ancestry class | pairs | unique events | event fraction | 68% interval |",
        "|---|---|---|---|---|",
    ]
    for r in sel:
        lines.append(f"| {r['mc_pair_class']} | {r['n_pairs']} | {r['n_events']} "
                     f"| {100 * r['fraction']:.1f}% | "
                     f"[{100 * r['wilson68_low']:.1f}, "
                     f"{100 * r['wilson68_high']:.1f}]% |")
    met = v["met"]
    mcorr_truth = v["m_corr_minus_true_B_mass"]
    direction = v["direction_proxy_cost"]
    eg_reco = v["egstar_reco_minus_truth"]
    lines += [
        "",
        "## Validation",
        f"- MissingET convention (not a closure claim): |MET + sum p_vis| "
        f"median {_fmt_stat(met['convention_test'], 'median', '.1e')} GeV, p95 "
        f"{_fmt_stat(met['convention_test'], 'p95', '.1e')} GeV over "
        f"{met['convention_test'].get('n')} events, i.e. MET = -sum(p_vis); "
        f"the opposite sign assignment gives "
        f"{_fmt_stat(met['opposite_sign_hypothesis'], 'median')} GeV median, so "
        f"the test discriminates the two conventions. Both signs are "
        f"reported, neither is assumed.",
        f"- Missing energy vs generator neutrinos: bias "
        f"{_fmt_stat(v['missing_energy_vs_generator_neutrinos'], 'median')} GeV, "
        f"68% [{_fmt_stat(v['missing_energy_vs_generator_neutrinos'], 'q16')}, "
        f"{_fmt_stat(v['missing_energy_vs_generator_neutrinos'], 'q84')}] GeV",
        f"- Hemisphere axis vs true B direction (same-b pairs): median "
        f"{_deg(v['hemisphere_direction_vs_true_B'].get('median'))} deg, "
        f"68% [{_deg(v['hemisphere_direction_vs_true_B'].get('q16'))}, "
        f"{_deg(v['hemisphere_direction_vs_true_B'].get('q84'))}] deg",
        f"- m_corr - m(B_true) (same-b pairs): median "
        f"{_fmt_stat(mcorr_truth, 'median')} GeV, 68% "
        f"[{_fmt_stat(mcorr_truth, 'q16')}, "
        f"{_fmt_stat(mcorr_truth, 'q84')}] GeV. These pairs "
        f"have an incomplete visible system (other B daughters are missing), "
        f"so this is a lower-bound consistency check, not a resolution of "
        f"the signal topology.",
        f"- Direction proxy cost (same visible system, axis vs true B "
        f"direction): m_corr shift median "
        f"{_fmt_stat(direction['m_corr_axis_minus_true_direction'], 'median')} "
        f"GeV (68% "
        f"[{_fmt_stat(direction['m_corr_axis_minus_true_direction'], 'q16')}, "
        f"{_fmt_stat(direction['m_corr_axis_minus_true_direction'], 'q84')}]), "
        f"E*(gamma) max-root shift median "
        f"{_fmt_stat(direction['egstar_max_axis_minus_true_direction'], 'median', '.3f')} "
        f"GeV (68% "
        f"[{_fmt_stat(direction['egstar_max_axis_minus_true_direction'], 'q16')}, "
        f"{_fmt_stat(direction['egstar_max_axis_minus_true_direction'], 'q84')}])",
        f"- E*(gamma) reco - truth (max root): median "
        f"{_fmt_stat(eg_reco['max_root'], 'median')} GeV, "
        f"68% [{_fmt_stat(eg_reco['max_root'], 'q16')}, "
        f"{_fmt_stat(eg_reco['max_root'], 'q84')}] GeV. "
        f"Also contaminated by the incomplete visible system, so the clean "
        f"number is the direction-proxy cost above; root ambiguity alone is "
        f"{_fmt_stat(eg_reco['root_ambiguity'], 'median')} "
        f"GeV median.",
        "",
        "## Limitations (pilot)",
        "- 1000 events from one file: every fraction carries a binomial "
        "uncertainty of order 1/sqrt(N_events) and is a pilot composition, "
        "not a selection rate or an expected yield.",
        "- The EDM4hep file has no reconstructed primary or secondary vertex "
        "collection; the origin is the PV proxy and no vertex fit is done.",
        "- Photon candidates use a lab-frame E >= 0.5 GeV threshold.  The "
        "mapping of that threshold onto the generator E*(gamma) > 1 GeV "
        "fiducial, and the acceptance loss it implies, has to be taken from "
        "the signal benchmark; the background file cannot measure it.  The "
        "lepton threshold comes from the card identification turn-on and "
        "constrains leptons only.",
        "- The B direction is the thrust-hemisphere axis; the E*(gamma) proxy "
        "inherits that angular error (validation above), and the cut is "
        "deliberately conservative (both massless solutions above threshold).",
        "- A pure Z->bb file cannot measure light-flavour rejection of the "
        "b-proxy or of any cut; it only demonstrates the machinery.",
        "- No generator-level B -> l nu gamma decay is expected to be "
        "populated at this statistics, so `same_B_direct_photon` is an "
        "upper-bound diagnostic, not a signal yield.",
        "",
        "## Next step",
        "Re-run the same command on 8-16 independent files with distinct "
        "`--out-dir`/`--tag` values and merge event-level counters; only then "
        "quote a per-Z->bb rate with its MC uncertainty.",
        "",
    ]
    return "\n".join(lines)


def _deg(x):
    return float("nan") if x is None else float(x) * 180.0 / math.pi


def _plots(out, rows_ev, rows_c, composition):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figdir = out / "plots"
    figdir.mkdir(parents=True, exist_ok=True)
    sel = [r for r in rows_c if r["pass_all"]]
    others = [r for r in rows_c if not r["pass_all"]]
    figkw = {"figsize": (5.2, 3.8), "dpi": 140, "constrained_layout": True}

    def _hist(ax, data, bins, label, **kw):
        vals = [v for v in data if v is not None and math.isfinite(v)]
        if vals:
            ax.hist(vals, bins=bins, histtype="step",
                    label=f"{label} ({len(vals)})", **kw)

    with plt.rc_context({"font.size": 9}):
        fig, ax = plt.subplots(**figkw)
        _hist(ax, [r["m_corr"] for r in others], np.linspace(0, 12, 49), "all pairs")
        _hist(ax, [r["m_corr"] for r in sel], np.linspace(0, 12, 49), "selected")
        ax.set(xlabel=r"$m_{\rm corr}(\ell\gamma)$ [GeV]", ylabel="pairs / 250 MeV")
        ax.legend()
        fig.savefig(figdir / "m_corr.png")
        plt.close(fig)

        fig, ax = plt.subplots(**figkw)
        _hist(ax, [r["m_vis"] for r in others], np.linspace(0, 12, 49), "all pairs")
        _hist(ax, [r["m_vis"] for r in sel], np.linspace(0, 12, 49), "selected")
        ax.set(xlabel=r"$m(\ell\gamma)$ [GeV]", ylabel="pairs / 250 MeV")
        ax.legend()
        fig.savefig(figdir / "m_vis.png")
        plt.close(fig)

        fig, ax = plt.subplots(**figkw)
        _hist(ax, [r["e_gamma_star_max"] for r in others],
              np.linspace(0, 8, 41), "all pairs")
        _hist(ax, [r["e_gamma_star_max"] for r in sel], np.linspace(0, 8, 41),
              "selected")
        ax.axvline(EGAMMA_STAR_MIN, color="k", ls="--", lw=1)
        ax.set(xlabel=r"reco $E^{*}_{\gamma}$ [GeV]", ylabel="pairs / 200 MeV")
        ax.set_yscale("log")
        ax.legend()
        fig.savefig(figdir / "e_gamma_star.png")
        plt.close(fig)

        rows = [r for r in composition
                if r["set"] == "selected" and r["basis"] == "events"]
        if rows:
            fig, ax = plt.subplots(figsize=(6.6, 3.8), dpi=140,
                                   constrained_layout=True)
            x = [100 * r["fraction"] for r in rows]
            lo = [100 * (r["fraction"] - r["wilson68_low"]) for r in rows]
            hi = [100 * (r["wilson68_high"] - r["fraction"]) for r in rows]
            ax.barh([r["mc_pair_class"] for r in rows], x, xerr=[lo, hi],
                    color="C0", alpha=0.85)
            ax.set(xlabel="unique events with >=1 selected pair [%]")
            fig.savefig(figdir / "composition_selected.png")
            plt.close(fig)

        em = [r["e_miss"] for r in rows_ev if math.isfinite(r["e_miss"])]
        if em:
            fig, ax = plt.subplots(**figkw)
            ax.hist(em, bins=50, histtype="step")
            ax.set(xlabel=r"$\sqrt{s}-\sum E_{\rm vis}$ [GeV]", ylabel="events")
            fig.savefig(figdir / "e_miss.png")
            plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
