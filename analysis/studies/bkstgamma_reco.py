# Author: Renato Quagliani (rquaglia@cern.ch)
"""B0 / Bs -> K*0(-> K pi) gamma Stage-1 reconstruction (v5-scale chain).

Two opposite-charge tracks from all charged reconstructed particles, both K/pi
mass assignments tried (no hadron PID in Delphes IDEA), K* window, vertex fit
as in the Bs -> mu mu gamma chain, plus one photon. Candidates are built blind
of truth; labels are attached after building (bkstgamma_candidate_truth.h).
"""

import json
import math
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from emulation import calo_container as calo, stage1 as calo_stage1  # noqa: E402
import calo_designs  # noqa: E402
import truth_pid  # noqa: E402
import mva_features  # noqa: E402

processList = {}
analysisName = "bkstgamma_reco"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4
includePaths = ["bs_candidate_builder.h", "bs_candidate_truth.h", "bkstgamma_candidate_builder.h",
                "bkstgamma_candidate_truth.h", "photon_smearing.h", "calo_emulation.h", "calo_emulation_kpi.h", "truth_pid.h"]

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = Path(os.environ.get("LB_RECO_CONFIG", REPO_ROOT / "config" / "bkstgamma_reco_v5_calo_designs.json"))
CONFIG = json.loads(CONFIG_PATH.read_text())
includePaths = includePaths + mva_features.includes(CONFIG)

# Keep this positional mapping synchronized with BKstGammaBuilder::Config.
_KEYS = ("kaon_mass_gev", "pion_mass_gev", "kst_mass_gev", "kst_half_window_gev", "vertex_max_chi2",
         "min_track_d0sig", "min_flight_xyz_mm", "min_vertex_flight_xyz_sig", "b_mass_min_gev", "b_mass_max_gev")
VALUES = [float(CONFIG[k]) for k in _KEYS]
REQUIRE_SAME_HEMISPHERE = bool(CONFIG["require_same_hemisphere"])
TRUTH_PARENT_PDG = int(CONFIG.get("truth_parent_pdg_abs", 511))
CALO_DESIGNS = calo_designs.load(CONFIG)
SCENARIO = calo_stage1.scenario(CONFIG)  # whole-event emulation, off by default
includePaths = includePaths + calo_stage1.includes(SCENARIO)
if not (all(math.isfinite(v) for v in VALUES) and VALUES[8] < VALUES[9] and VALUES[3] > 0.):
    raise ValueError(f"Invalid B -> K* gamma reconstruction config: {CONFIG_PATH}")
CPP_CONFIG = ("FCCAnalyses::BKstGammaBuilder::Config{" + ", ".join(repr(v) for v in VALUES) +
              f", {'true' if REQUIRE_SAME_HEMISPHERE else 'false'}" + "}")

_COUNTS = ["n_track_pairs", "n_pairs_in_window", "n_vertex_fits", "n_pairs_fit_good", "n_kst",
           "n_bk_before_mass_window", "n_bk_before_hemisphere", "n_bk", "pv_valid", "n_pv_tracks", "thrust_value"]
_KST = ["kst_kaon_index", "kst_pion_index", "kst_hypothesis", "kst_mass", "kst_pt", "kst_px", "kst_py", "kst_pz",
        "kst_energy", "kst_vertex_x", "kst_vertex_y", "kst_vertex_z", "kst_vertex_chi2", "kst_flight_xyz",
        "kst_flight_xyz_sig", "kst_kaon_d0sig", "kst_pion_d0sig"]
_BK = ["bk_kst_slot", "bk_kaon_index", "bk_pion_index", "bk_photon_index", "bk_hypothesis", "bk_mass", "bk_pt",
       "bk_energy", "bk_kst_mass", "bk_px", "bk_py", "bk_pz", "bk_photon_energy", "bk_same_hemisphere"]
_TRUTH = ["reco_mc_index", "reco_mc_pdg", "reco_mc_parent_index", "reco_mc_parent_pdg", "bk_truth_matched",
          "bk_hypothesis_correct", "bk_mc_index", "bk_mc_pdg", "n_truth_matched_bk"]


def build_dataframe(df, config_expression, filter_empty_candidates=True):
    """Same PV/thrust/association plumbing as bs2mumu_gamma_reco.build_dataframe."""
    df, view = calo_stage1.attach(df, SCENARIO)
    df = (df.Define("PrimaryTracks", "VertexFitterSimple::get_PrimaryTracks("
                    "EFlowTrack_1, true, 4.5, 20e-3, 300, 0., 0., 0.)")
            .Define("PrimaryVertexObject", "VertexFitterSimple::VertexFitter_Tk("
                    "1, PrimaryTracks, true, 4.5, 20e-3, 300, 0., 0., 0., false)"))
    df = df.Define("InputSelection", "FCCAnalyses::BKstGammaBuilder::inspect("
                   f"{view.particles}, EFlowTrack_1, PrimaryVertexObject, {view.photons})")
    for name, field in (("input_has_pv", "has_pv"), ("input_n_plus", "n_plus"), ("input_n_minus", "n_minus"),
                        ("input_n_photons", "n_photons")):
        df = df.Define(name, "InputSelection." + field)
    df = (df.Filter("input_has_pv == 1", "has reconstructed PV")
            .Filter("input_n_photons >= 1", "at least one selected photon")
            .Filter("input_n_plus >= 1 && input_n_minus >= 1", "opposite-charge tracks available"))
    df = df.Define("PrimaryTrackMask", "VertexFitterSimple::IsPrimary_forTracks(EFlowTrack_1, PrimaryTracks)")
    df = df.Define("EventThrust", "Algorithms::calculate_thrust()("
                   f"ReconstructedParticle::get_px({view.particles}), "
                   f"ReconstructedParticle::get_py({view.particles}), "
                   f"ReconstructedParticle::get_pz({view.particles}))")
    df = df.Define("candidates", f"FCCAnalyses::BKstGammaBuilder::build({view.particles}, EFlowTrack_1, "
                   f"PrimaryVertexObject, PrimaryTrackMask, {view.photons}, EventThrust, " +
                   config_expression + ")")
    df = df.Define("candidate_truth", f"FCCAnalyses::BKstGammaTruth::label(candidates, {view.particles}, "
                   f"Particle, {view.assoc_reco}, {view.assoc_mc}, MCParents, {TRUTH_PARENT_PDG})")
    for name in _COUNTS + _KST + _BK:
        df = df.Define(name, "candidates." + name)
    for name in _TRUTH:
        df = df.Define(name, "candidate_truth." + name)
    df = calo_designs.attach(df, CALO_DESIGNS, "emulate_kpi", "bk")
    df = truth_pid.attach(df, CONFIG, "bk", view)
    if filter_empty_candidates:
        df = df.Filter("n_bk > 0", "at least one selected B -> K* gamma candidate")
    # MVA training features (off unless mva_features is set), after the candidate filter.
    df = mva_features.attach(df, CONFIG, "bk", particles=view.particles,
                             tag_particles=calo_stage1.tag_particles(SCENARIO, view))
    return df


class RDFanalysis:
    @staticmethod
    def analysers(df):
        return build_dataframe(df, CPP_CONFIG)

    @staticmethod
    def output():
        return ["event_entry"] + _COUNTS + _KST + _BK + _TRUTH + calo_designs.branches(CALO_DESIGNS, "bk") + truth_pid.branches(CONFIG, "bk") + mva_features.branches(CONFIG, "bk") + calo_stage1.branches(SCENARIO)
