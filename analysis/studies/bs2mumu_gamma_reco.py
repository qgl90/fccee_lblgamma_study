# Author: Renato Quagliani (rquaglia@cern.ch)
"""Bs -> mu+ mu- gamma Stage-1 reconstruction (v5-scale chain).

Genuine dimuon + photon candidate building, cleanly separated from the
Lambda_b -> Lambda gamma code (no imports from the lb modules). Muons are
taken from the Delphes Muon collection (perfect ID assumption). Candidates
are built blind of truth; labels are attached after candidate building via
bs_candidate_truth.h. Uses the same PV/thrust/MC-association plumbing as
the Lambda_b chain so response conventions stay identical.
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
analysisName = "bs2mumu_gamma_reco"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4
includePaths = ["bs_candidate_builder.h", "bs_candidate_truth.h",
                "photon_smearing.h", "calo_emulation.h", "truth_pid.h"]

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = Path(os.environ.get(
    "LB_RECO_CONFIG", REPO_ROOT / "config" / "bs_reco_v5.json"))
CONFIG = json.loads(CONFIG_PATH.read_text())
includePaths = includePaths + mva_features.includes(CONFIG)

# Keep this positional mapping synchronized with
# BsMuMuGammaBuilder::Config. A changed threshold requires a new output
# name and a paired baseline run.
MUON_MASS = float(CONFIG["muon_mass_gev"])
MAX_CHI2 = float(CONFIG["vertex_max_chi2"])
REQUIRE_NONPRIMARY = bool(CONFIG.get("require_nonprimary_tracks", False))
MIN_TRACK_SIG = float(CONFIG["min_track_d0sig"])
MIN_FLIGHT_XYZ = float(CONFIG.get("min_flight_xyz_mm", 0.))
MIN_VERTEX_XYZ_SIG = float(CONFIG.get("min_vertex_flight_xyz_sig", 0.))
DIMUON_MASS_MIN = float(CONFIG.get("dimuon_mass_min_gev", -1.))
DIMUON_MASS_MAX = float(CONFIG.get("dimuon_mass_max_gev", -1.))
BS_MASS_MIN = float(CONFIG["bs_mass_min_gev"])
BS_MASS_MAX = float(CONFIG["bs_mass_max_gev"])
REQUIRE_SAME_HEMISPHERE = bool(CONFIG["require_same_hemisphere"])
# b-meson PDG the truth labels match against; 531 for Bs, 511 for B0.
TRUTH_PARENT_PDG = int(CONFIG.get("truth_parent_pdg_abs", 531))
# Plug-and-play photon smearing scenarios (truth rebuild; empty by default).
# Each entry: {name, stochastic, constant, electronics, angular}; -1 disables
# a term. One branch bs_mass_smear_<name> per entry, nominal untouched.
SMEAR_SCENARIOS = CONFIG.get("smearing_scenarios", [])
# Calorimeter-design emulation (calo_emulation.h via calo_designs.py); empty by default.
CALO_DESIGNS = calo_designs.load(CONFIG)
SCENARIO = calo_stage1.scenario(CONFIG)  # whole-event emulation, off by default
includePaths = includePaths + calo_stage1.includes(SCENARIO)
for _sc in SMEAR_SCENARIOS:
    if not isinstance(_sc.get("name"), str) or not _sc["name"].isalnum():
        raise ValueError(f"Invalid smearing scenario name: {_sc}")
if not (math.isfinite(MUON_MASS) and MUON_MASS > 0. and
        BS_MASS_MIN < BS_MASS_MAX and
        isinstance(REQUIRE_NONPRIMARY, bool) and
        isinstance(REQUIRE_SAME_HEMISPHERE, bool)):
    raise ValueError(f"Invalid Bs mumu gamma reconstruction config: {CONFIG_PATH}")


def cpp_config():
    """Build one validated C++ config expression."""
    return ("FCCAnalyses::BsMuMuGammaBuilder::Config{" +
            f"{MUON_MASS!r}, {MAX_CHI2!r}, "
            f"{'true' if REQUIRE_NONPRIMARY else 'false'}, "
            f"{MIN_TRACK_SIG!r}, {MIN_FLIGHT_XYZ!r}, {MIN_VERTEX_XYZ_SIG!r}, "
            f"{DIMUON_MASS_MIN!r}, {DIMUON_MASS_MAX!r}, "
            f"{BS_MASS_MIN!r}, {BS_MASS_MAX!r}, "
            f"{'true' if REQUIRE_SAME_HEMISPHERE else 'false'}" + "}")


CPP_CONFIG = cpp_config()

_COUNTS = [
    "n_muon_pairs", "n_pairs_nonprimary", "n_vertex_fits",
    "n_dimuons_fit_valid", "n_dimuons_fit_good", "n_dimuons",
    "n_bs_before_mass_window", "n_bs_before_hemisphere", "n_bs",
    "pv_valid", "n_pv_tracks", "pv_x", "pv_y", "pv_z",
    "thrust_value", "thrust_x", "thrust_y", "thrust_z",
    # event prerequisites, recorded for the surviving events
    "input_has_pv", "input_n_muons", "input_n_mu_plus",
    "input_n_mu_minus", "input_n_photons",
]
_DIMUON = [
    "dimuon_muplus_index", "dimuon_muminus_index", "dimuon_nonprimary",
    "dimuon_mass", "dimuon_pt",
    "dimuon_px", "dimuon_py", "dimuon_pz", "dimuon_energy",
    "dimuon_muplus_px", "dimuon_muplus_py", "dimuon_muplus_pz",
    "dimuon_muplus_energy",
    "dimuon_muminus_px", "dimuon_muminus_py", "dimuon_muminus_pz",
    "dimuon_muminus_energy",
    "dimuon_muplus_d0", "dimuon_muminus_d0",
    "dimuon_muplus_d0sig", "dimuon_muminus_d0sig",
    "dimuon_vertex_x", "dimuon_vertex_y", "dimuon_vertex_z",
    "dimuon_vertex_chi2", "dimuon_flight_xyz", "dimuon_flight_xyz_sig",
]
_BS = [
    "bs_dimuon_slot", "bs_muplus_index", "bs_muminus_index",
    "bs_photon_index", "bs_mass", "bs_pt", "bs_energy", "bs_dimuon_mass",
    "bs_px", "bs_py", "bs_pz",
    "bs_photon_px", "bs_photon_py", "bs_photon_pz", "bs_photon_energy",
    "bs_same_hemisphere", "bs_dimuon_thrust_cos", "bs_photon_thrust_cos",
    "bs_thrust_cos",
]
_TRUTH = [
    "reco_mc_index", "reco_mc_pdg", "reco_mc_n_parents",
    "reco_mc_parent_index", "reco_mc_parent_pdg",
    "reco_mc_grandparent_index", "reco_mc_grandparent_pdg",
    "reco_mc_greatgrandparent_index", "reco_mc_greatgrandparent_pdg",
    "reco_p", "reco_energy", "reco_mc_p", "reco_mc_energy",
    "reco_mc_pt", "reco_mc_eta", "reco_mc_vertex_rxy",
    "dimuon_mass_hypothesis_correct", "dimuon_truth_matched",
    "dimuon_bs_mc_index",
    "bs_mass_hypothesis_correct", "bs_truth_matched", "bs_mc_index",
    "bs_mc_pdg", "n_truth_matched_bs",
]


def build_dataframe(df, config_expression, filter_empty_candidates=True):
    """Attach candidates and post-build truth labels.

    The event prerequisites filter output events before the (more expensive)
    candidate builds, so this snapshot cannot by itself measure the losses at
    those filters; the generated-chain audit provides the denominators.
    `event_entry` is retained to join event and candidate tables later.
    """
    df, view = calo_stage1.attach(df, SCENARIO)
    df = (df.Define("PrimaryTracks",
                    "VertexFitterSimple::get_PrimaryTracks("
                    "EFlowTrack_1, true, 4.5, 20e-3, 300, 0., 0., 0.)")
            .Define("PrimaryVertexObject",
                    "VertexFitterSimple::VertexFitter_Tk("
                    "1, PrimaryTracks, true, 4.5, 20e-3, 300, "
                    "0., 0., 0., false)"))
    df = df.Define("InputSelection",
                   "FCCAnalyses::BsMuMuGammaBuilder::inspect("
                   f"{view.particles}, PrimaryVertexObject, "
                   f"{view.muons}, {view.photons})")
    for name, field in (
            ("input_has_pv", "has_pv"),
            ("input_n_muons", "n_muons"),
            ("input_n_mu_plus", "n_mu_plus"),
            ("input_n_mu_minus", "n_mu_minus"),
            ("input_n_photons", "n_photons")):
        df = df.Define(name, "InputSelection." + field)
    df = (df.Filter("input_has_pv == 1", "has reconstructed PV")
            .Filter("input_n_photons >= 1", "at least one selected photon")
            .Filter("input_n_mu_plus >= 1 && input_n_mu_minus >= 1",
                    "opposite-charge muons available"))
    df = df.Define(
        "PrimaryTrackMask",
        "VertexFitterSimple::IsPrimary_forTracks(EFlowTrack_1, PrimaryTracks)")
    df = df.Define(
        "EventThrust",
        # Full reconstructed event, including the candidate daughters;
        # future global-event scenarios must document any exclusions.
        "Algorithms::calculate_thrust()("
        f"ReconstructedParticle::get_px({view.particles}), "
        f"ReconstructedParticle::get_py({view.particles}), "
        f"ReconstructedParticle::get_pz({view.particles}))")
    df = df.Define("candidates",
                   "FCCAnalyses::BsMuMuGammaBuilder::build("
                   f"{view.particles}, EFlowTrack_1, "
                   "PrimaryVertexObject, PrimaryTrackMask, "
                   f"{view.muons}, {view.photons}, "
                   "EventThrust, " + config_expression + ")")
    df = df.Define("candidate_truth",
                   "FCCAnalyses::BsMuMuGammaTruth::label("
                   f"candidates, {view.particles}, Particle, "
                   f"{view.assoc_reco}, {view.assoc_mc}, MCParents, " +
                   str(TRUTH_PARENT_PDG) + ")")
    candidate_fields = [f for f in _COUNTS + _DIMUON + _BS
                        if not f.startswith("input_")]
    for name in candidate_fields:
        df = df.Define(name, "candidates." + name)
    for name in _TRUTH:
        df = df.Define(name, "candidate_truth." + name)
    for sc in SMEAR_SCENARIOS:
        df = df.Define(
            f"bs_mass_smear_{sc['name']}",
            "FCCAnalyses::PhotonSmearing::smeared_mumu_masses("
            "candidates, candidate_truth, Particle, event_entry, "
            f"{sc.get('stochastic', -1.)!r}, {sc.get('constant', -1.)!r}, "
            f"{sc.get('electronics', -1.)!r}, {sc.get('angular', -1.)!r})")
    df = calo_designs.attach(df, CALO_DESIGNS, "emulate_mumu", "bs")
    df = truth_pid.attach(df, CONFIG, "bs", view)
    if filter_empty_candidates:
        # After candidate construction on purpose: an event can only be
        # rejected once the fully selected Bs list is known. It reduces
        # downstream output/flattening, not fit CPU time.
        df = df.Filter("n_bs > 0", "at least one selected Bs candidate")
    # MVA training features (off unless mva_features is set), after the candidate filter.
    df = mva_features.attach(df, CONFIG, "bs", particles=view.particles,
                             tag_particles=calo_stage1.tag_particles(SCENARIO, view))
    return df


class RDFanalysis:
    @staticmethod
    def analysers(df):
        return build_dataframe(df, CPP_CONFIG)

    @staticmethod
    def output():
        return (["event_entry"] +
                [f for f in _COUNTS + _DIMUON + _BS
                 if not f.startswith("input_")] +
                _TRUTH +
                [f"bs_mass_smear_{sc['name']}" for sc in SMEAR_SCENARIOS] +
                calo_designs.branches(CALO_DESIGNS, "bs") + truth_pid.branches(CONFIG, "bs") +
                mva_features.branches(CONFIG, "bs") + calo_stage1.branches(SCENARIO))
