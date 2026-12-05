# Author: Renato Quagliani (rquaglia@cern.ch)
"""Bs -> gamma gamma Stage-1 reconstruction.

Pure-calorimeter channel in the same radiative-B programme as
bs2mumu_gamma_reco.py: diphoton candidates from the Delphes Photon
collection, built blind of truth, labels attached after building. Same
thrust/association plumbing and sign-invariant hemisphere rule as the
other modes. No vertex or flight requirements (no tracking handles).
"""

import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calo_designs  # noqa: E402
import mva_features  # noqa: E402

processList = {}
analysisName = "b2gammagamma_reco"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4
includePaths = ["b2gammagamma_candidate_builder.h",
                "b2gammagamma_candidate_truth.h", "photon_smearing.h", "calo_emulation.h"]

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = Path(os.environ.get(
    "LB_RECO_CONFIG", REPO_ROOT / "config" / "b2gammagamma_reco_v5.json"))
CONFIG = json.loads(CONFIG_PATH.read_text())
includePaths = includePaths + mva_features.includes(CONFIG)

GG_MASS_MIN = float(CONFIG["gammagamma_mass_min_gev"])
GG_MASS_MAX = float(CONFIG["gammagamma_mass_max_gev"])
REQUIRE_SAME_HEMISPHERE = bool(CONFIG["require_same_hemisphere"])
TRUTH_PARENT_PDG = int(CONFIG.get("truth_parent_pdg_abs", 531))
# Plug-and-play photon smearing scenarios (truth rebuild; empty by default).
SMEAR_SCENARIOS = CONFIG.get("smearing_scenarios", [])
# Calorimeter-design emulation (calo_emulation.h via calo_designs.py); empty by default.
CALO_DESIGNS = calo_designs.load(CONFIG)
for _sc in SMEAR_SCENARIOS:
    if not isinstance(_sc.get("name"), str) or not _sc["name"].isalnum():
        raise ValueError(f"Invalid smearing scenario name: {_sc}")
if not (GG_MASS_MIN < GG_MASS_MAX and
        isinstance(REQUIRE_SAME_HEMISPHERE, bool)):
    raise ValueError(f"Invalid Bs gamma gamma config: {CONFIG_PATH}")


def cpp_config():
    return ("FCCAnalyses::B2GammaGammaBuilder::Config{" +
            f"{GG_MASS_MIN!r}, {GG_MASS_MAX!r}, "
            f"{'true' if REQUIRE_SAME_HEMISPHERE else 'false'}" + "}")


CPP_CONFIG = cpp_config()

_COUNTS = [
    "n_pairs", "n_gg_before_mass_window", "n_gg_before_hemisphere", "n_gg",
    "thrust_value", "thrust_x", "thrust_y", "thrust_z",
]
_GG = [
    "gg_photon1_index", "gg_photon2_index",
    "gg_mass", "gg_pt", "gg_energy", "gg_px", "gg_py", "gg_pz",
    "gg_photon1_px", "gg_photon1_py", "gg_photon1_pz", "gg_photon1_energy",
    "gg_photon2_px", "gg_photon2_py", "gg_photon2_pz", "gg_photon2_energy",
    "gg_opening_angle", "gg_energy_asymmetry",
    "gg_same_hemisphere", "gg_photon1_thrust_cos", "gg_photon2_thrust_cos",
]
_TRUTH = [
    "reco_mc_index", "reco_mc_pdg", "reco_mc_n_parents",
    "reco_mc_parent_index", "reco_mc_parent_pdg",
    "reco_mc_grandparent_index", "reco_mc_grandparent_pdg",
    "gg_truth_matched", "gg_mc_index", "gg_mc_pdg",
    "gg_photon1_matched", "gg_photon2_matched",
    "gg_photon1_parent_pdg", "gg_photon2_parent_pdg",
    "n_truth_matched_gg",
]


def build_dataframe(df, config_expression, filter_empty_candidates=True):
    """Attach candidates and post-build truth labels."""
    df = df.Define(
        "EventThrust",
        "Algorithms::calculate_thrust()("
        "ReconstructedParticle::get_px(ReconstructedParticles), "
        "ReconstructedParticle::get_py(ReconstructedParticles), "
        "ReconstructedParticle::get_pz(ReconstructedParticles))")
    df = (df.Alias("SelectedPhotonIndices", "Photon#0.index")
            .Define("InputSelection",
                    "FCCAnalyses::B2GammaGammaBuilder::inspect("
                    "ReconstructedParticles, SelectedPhotonIndices)"))
    df = df.Define("input_n_photons", "InputSelection.n_photons")
    df = df.Filter("input_n_photons >= 2", "at least two selected photons")
    df = (df.Alias("AssocReco", "MCRecoAssociations#0.index")
            .Alias("AssocMC", "MCRecoAssociations#1.index")
            .Alias("MCParents", "Particle#0.index")
            .Define("event_entry",
                    "static_cast<unsigned long long>(rdfentry_)")
            .Define("candidates",
                    "FCCAnalyses::B2GammaGammaBuilder::build("
                    "ReconstructedParticles, SelectedPhotonIndices, "
                    "EventThrust, " + config_expression + ")"))
    df = df.Define("candidate_truth",
                   "FCCAnalyses::B2GammaGammaTruth::label("
                   "candidates, ReconstructedParticles, Particle, "
                   "AssocReco, AssocMC, MCParents, " +
                   str(TRUTH_PARENT_PDG) + ")")
    for name in _COUNTS + _GG:
        df = df.Define(name, "candidates." + name)
    for name in _TRUTH:
        df = df.Define(name, "candidate_truth." + name)
    for sc in SMEAR_SCENARIOS:
        df = df.Define(
            f"gg_mass_smear_{sc['name']}",
            "FCCAnalyses::PhotonSmearing::smeared_gg_masses("
            "candidates, candidate_truth, Particle, event_entry, "
            f"{sc.get('stochastic', -1.)!r}, {sc.get('constant', -1.)!r}, "
            f"{sc.get('electronics', -1.)!r}, {sc.get('angular', -1.)!r})")
    df = calo_designs.attach(df, CALO_DESIGNS, "emulate_gg", "gg")
    if filter_empty_candidates:
        df = df.Filter("n_gg > 0", "at least one diphoton candidate")
    # MVA training features (off unless mva_features is set), after the candidate filter.
    df = mva_features.attach(df, CONFIG, "gg")
    return df


class RDFanalysis:
    @staticmethod
    def analysers(df):
        return build_dataframe(df, CPP_CONFIG)

    @staticmethod
    def output():
        return (["event_entry"] + _COUNTS + _GG + _TRUTH +
                [f"gg_mass_smear_{sc['name']}" for sc in SMEAR_SCENARIOS] +
                calo_designs.branches(CALO_DESIGNS, "gg") + mva_features.branches(CONFIG, "gg"))
