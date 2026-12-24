# Author: Renato Quagliani (rquaglia@cern.ch)
"""Bs -> phi(-> K+ K-) gamma Stage-1 reconstruction on the whole-event calorimeter emulation.

Reuses the two-track builder of the K*0 gamma chain (bkstgamma_candidate_builder.h) with two kaon masses, one mass
assignment and a phi window. There is no hadron PID: every opposite-charge pair in the window is a phi candidate, and
``bp_pid_ok`` (truth) marks true K+ K- pairs for the perfect-PID scenario. Candidates are built blind of truth.
Output: ``phi_*`` per fitted pair, ``bp_*`` per B candidate (``bp_phi_slot`` links them), decay times from b_decay_time.py.
"""

import json
import math
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from emulation import stage1 as calo_stage1  # noqa: E402
import b_decay_time  # noqa: E402
import mva_features  # noqa: E402
import truth_pid  # noqa: E402

processList = {}
analysisName = "bs2phigamma_reco"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = Path(os.environ.get("LB_RECO_CONFIG", REPO_ROOT / "config" / "bs2phigamma_reco_v6.json"))
CONFIG = json.loads(CONFIG_PATH.read_text())
SCENARIO = calo_stage1.scenario(CONFIG)
# Preselection (v7): minimum candidate energy, with a cheap event filter before the slow steps, and event-shape variables.
B_ENERGY_MIN = float(CONFIG.get("b_energy_min_gev", 0.))
TOPOLOGY = bool(CONFIG.get("event_topology", False))
_TOP = ("cos_thrust_b", "cos_thrust_hh", "cos_thrust_gamma", "angle_hh_gamma", "cos_helicity", "e_same_rest",
        "e_same_rest_charged", "e_opp", "e_opp_charged", "b_energy_fraction", "e_cone03", "e_cone05", "e_cone10",
        "n_cone03", "n_cone05", "n_cone10", "n_displaced_same", "n_displaced_opp")
includePaths = (["bs_candidate_builder.h", "bs_candidate_truth.h", "bkstgamma_candidate_builder.h",
                 "bkstgamma_candidate_truth.h", "truth_pid.h", b_decay_time.HEADER]
                + (["event_topology.h"] if TOPOLOGY or B_ENERGY_MIN > 0 else []) + mva_features.includes(CONFIG) + calo_stage1.includes(SCENARIO))

# Order of BKstGammaBuilder::Config; the K* fields hold the phi window and both track masses are the kaon mass.
_KEYS = ("kaon_mass_gev", "kaon_mass_gev", "phi_mass_gev", "phi_half_window_gev", "vertex_max_chi2",
         "min_track_d0sig", "min_flight_xyz_mm", "min_vertex_flight_xyz_sig", "b_mass_min_gev", "b_mass_max_gev")
VALUES = [float(CONFIG[k]) for k in _KEYS]
if not (all(math.isfinite(v) for v in VALUES) and VALUES[8] < VALUES[9] and VALUES[3] > 0.):
    raise ValueError(f"Invalid Bs -> phi gamma reconstruction config: {CONFIG_PATH}")
CPP_CONFIG = ("FCCAnalyses::BKstGammaBuilder::Config{" + ", ".join(repr(v) for v in VALUES) +
              f", {'true' if CONFIG['require_same_hemisphere'] else 'false'}, false, {B_ENERGY_MIN!r}}}")
B_MASS = float(CONFIG["b_mass_gev"])
TRUTH_PARENT_PDG = int(CONFIG["truth_parent_pdg_abs"])
PHOTON_RESOLUTION = b_decay_time.photon_resolution(SCENARIO.design and SCENARIO.design["name"],
                                                   SCENARIO.table or b_decay_time.TABLE)

# output name -> field of BKstGammaBuilder::Result
_COUNTS = {**{n: n for n in ("n_track_pairs", "n_pairs_in_window", "n_vertex_fits", "n_pairs_fit_good", "pv_valid",
                             "n_pv_tracks", "thrust_value")},
           "n_phi": "n_kst", "n_bp_before_mass_window": "n_bk_before_mass_window",
           "n_bp_before_hemisphere": "n_bk_before_hemisphere", "n_bp": "n_bk"}
_PHI = {"phi_kplus_index": "kst_kaon_index", "phi_kminus_index": "kst_pion_index",
        "phi_kplus_d0sig": "kst_kaon_d0sig", "phi_kminus_d0sig": "kst_pion_d0sig",
        **{f"phi_{n}": f"kst_{n}" for n in ("mass", "pt", "px", "py", "pz", "energy", "vertex_x", "vertex_y", "vertex_z",
                                            "vertex_chi2", "flight_xyz", "flight_xyz_sig")}}
_BP = {"bp_phi_slot": "bk_kst_slot", "bp_kplus_index": "bk_kaon_index", "bp_kminus_index": "bk_pion_index",
       "bp_phi_mass": "bk_kst_mass",
       **{f"bp_{n}": f"bk_{n}" for n in ("photon_index", "mass", "pt", "energy", "px", "py", "pz", "photon_energy",
                                         "same_hemisphere")}}
_TRUTH = {**{n: n for n in ("reco_mc_index", "reco_mc_pdg", "reco_mc_parent_index", "reco_mc_parent_pdg")},
          "bp_truth_matched": "bk_truth_matched", "bp_mc_index": "bk_mc_index", "bp_mc_pdg": "bk_mc_pdg",
          "n_truth_matched_bp": "n_truth_matched_bk"}


def build_dataframe(df, config_expression, filter_empty_candidates=True):
    """Same PV/thrust/association plumbing as bkstgamma_reco.build_dataframe."""
    df, view = calo_stage1.attach(df, SCENARIO)
    if B_ENERGY_MIN > 0:
        cuts = ", ".join(repr(float(CONFIG[k])) for k in ("kaon_mass_gev", "kaon_mass_gev", "phi_mass_gev", "phi_half_window_gev",
                                                          "b_mass_min_gev", "b_mass_max_gev"))
        df = (df.Define("may_have_candidate", "FCCAnalyses::EventTopology::may_have_candidate("
                        f"{view.particles}, {view.photons}, {cuts}, {B_ENERGY_MIN!r})")
                .Filter("may_have_candidate", "pair and photon near the candidate cuts"))
    df = (df.Define("PrimaryTracks", "VertexFitterSimple::get_PrimaryTracks("
                    "EFlowTrack_1, true, 4.5, 20e-3, 300, 0., 0., 0.)")
            .Define("PrimaryVertexObject", "VertexFitterSimple::VertexFitter_Tk("
                    "1, PrimaryTracks, true, 4.5, 20e-3, 300, 0., 0., 0., false)")
            .Define("InputSelection", "FCCAnalyses::BKstGammaBuilder::inspect("
                    f"{view.particles}, EFlowTrack_1, PrimaryVertexObject, {view.photons})"))
    for name, field in (("input_has_pv", "has_pv"), ("input_n_plus", "n_plus"), ("input_n_minus", "n_minus"),
                        ("input_n_photons", "n_photons")):
        df = df.Define(name, "InputSelection." + field)
    df = (df.Filter("input_has_pv == 1", "has reconstructed PV")
            .Filter("input_n_photons >= 1", "at least one selected photon")
            .Filter("input_n_plus >= 1 && input_n_minus >= 1", "opposite-charge tracks available")
            .Define("PrimaryTrackMask", "VertexFitterSimple::IsPrimary_forTracks(EFlowTrack_1, PrimaryTracks)")
            .Define("EventThrust", "Algorithms::calculate_thrust()("
                    f"ReconstructedParticle::get_px({view.particles}), "
                    f"ReconstructedParticle::get_py({view.particles}), "
                    f"ReconstructedParticle::get_pz({view.particles}))")
            .Define("candidates", f"FCCAnalyses::BKstGammaBuilder::build({view.particles}, EFlowTrack_1, "
                    f"PrimaryVertexObject, PrimaryTrackMask, {view.photons}, EventThrust, {config_expression})"))
    if filter_empty_candidates:
        df = df.Filter("candidates.n_bk > 0", "at least one selected Bs -> phi gamma candidate")
    for name, field in {**_COUNTS, **_PHI, **_BP}.items():
        df = df.Define(name, "candidates." + field)
    df = b_decay_time.attach(df, "bp", view, ("candidates.bk_kaon_index", "candidates.bk_pion_index",
                                              "candidates.bk_photon_index"), B_MASS, PHOTON_RESOLUTION)
    # Truth labels, after all candidates and their observables are defined.
    df = df.Define("candidate_truth", f"FCCAnalyses::BKstGammaTruth::label(candidates, {view.particles}, "
                   f"Particle, {view.assoc_reco}, {view.assoc_mc}, MCParents, {TRUTH_PARENT_PDG}, 333, 321)")
    for name, field in _TRUTH.items():
        df = df.Define(name, "candidate_truth." + field)
    df = b_decay_time.attach_truth(df, "bp", "candidate_truth.bk_mc_index", "candidates.bk_kaon_index",
                                   "candidate_truth.reco_mc_index", B_MASS)
    df = truth_pid.attach(df, CONFIG, "bp", view)
    if TOPOLOGY:
        df = df.Define("bp_topology", f"FCCAnalyses::EventTopology::compute({view.particles}, PrimaryTrackMask, EventThrust, "
                       f"candidates.bk_kaon_index, candidates.bk_pion_index, candidates.bk_photon_index, {VALUES[0]!r})")
        for name in _TOP:
            df = df.Define(f"bp_top_{name}", f"bp_topology.{name}")
    return mva_features.attach(df, CONFIG, "bp", particles=view.particles,
                               tag_particles=calo_stage1.tag_particles(SCENARIO, view))


class RDFanalysis:
    @staticmethod
    def analysers(df):
        return build_dataframe(df, CPP_CONFIG)

    @staticmethod
    def output():
        return (["event_entry"] + [*_COUNTS, *_PHI, *_BP, *_TRUTH] + b_decay_time.branches("bp")
                + ([f"bp_top_{n}" for n in _TOP] if TOPOLOGY else [])
                + truth_pid.branches(CONFIG, "bp") + mva_features.branches(CONFIG, "bp") + calo_stage1.branches(SCENARIO))
