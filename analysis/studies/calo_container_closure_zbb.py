# Author: Renato Quagliani (rquaglia@cern.ch)
"""Bounded closure of truth-based full-container ECAL emulation on Z->bb.

Runs on central winter2023 IDEA Z->bb files.  For each event the module
keeps both:
  * ``nom_*``: the input Delphes ReconstructedParticles/Photon#0 output;
  * ``emu_<design>_*``: the complete rebuilt photon container from
    calo_container_emulation.h, followed by the same B->gamma gamma candidate
    builder and truth labeller used in the production chain.

The output is a diagnostic ntuple used by
``scripts/check_calo_container_closure.py`` to compare photon response
(selected photon energies/angles and their truth residuals), candidate counts
and reconstructed diphoton mass distributions.
"""
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calo_container_emulation as cce  # noqa: E402

processList = {}
analysisName = "calo_container_closure_zbb"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4
includePaths = [
    "b2gammagamma_candidate_builder.h",
    "b2gammagamma_candidate_truth.h",
    "photon_smearing.h",
    "calo_emulation.h",
    "calo_container_emulation.h",
]

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = Path(os.environ.get(
    "CALO_CONTAINER_CLOSURE_CONFIG",
    REPO_ROOT / "config" / "calo_container_closure_zbb.json"))
CONFIG = json.loads(CONFIG_PATH.read_text())
DESIGN_TABLE_PATH = REPO_ROOT / CONFIG.get(
    "design_table", "config/calo_designs_v3.json")
DESIGNS_ALL = json.loads(DESIGN_TABLE_PATH.read_text())["designs"]
DESIGN_NAMES = list(CONFIG.get("designs", ["idea_delphes"]))
DESIGN_BY_NAME = {d["name"]: d for d in DESIGNS_ALL}
DESIGNS = [DESIGN_BY_NAME[name] for name in DESIGN_NAMES]
ETA_MAX = float(CONFIG.get("eta_max", 3.0))
GG_MIN = float(CONFIG.get("gammagamma_mass_min_gev", 4.0))
GG_MAX = float(CONFIG.get("gammagamma_mass_max_gev", 6.5))
REQUIRE_SAME_HEMISPHERE = bool(CONFIG.get("require_same_hemisphere", True))
TRUTH_PARENT_PDG = int(CONFIG.get("truth_parent_pdg_abs", 531))
CPP_CONFIG = (
    "FCCAnalyses::B2GammaGammaBuilder::Config{" +
    f"{GG_MIN!r}, {GG_MAX!r}, "
    f"{'true' if REQUIRE_SAME_HEMISPHERE else 'false'}" + "}")


_CAND_SCALARS = [
    "n_pairs",
    "n_gg_before_mass_window",
    "n_gg_before_hemisphere",
    "n_gg",
]
_CAND_ARRAYS = [
    "gg_mass",
    "gg_photon1_energy",
    "gg_photon2_energy",
    "gg_opening_angle",
]
_TRUTH_ARRAYS = [
    "gg_truth_matched",
    "gg_mc_index",
    "gg_mc_pdg",
    "gg_photon1_matched",
    "gg_photon2_matched",
    "gg_photon1_parent_pdg",
    "gg_photon2_parent_pdg",
    "n_truth_matched_gg",
]
_PH_SCALARS = ["n_particles", "n_type22"]
_PH_ARRAYS = [
    "particle_index",
    "n_mc",
    "mc_index",
    "reco_energy",
    "reco_eta",
    "reco_phi",
    "truth_energy",
    "truth_eta",
    "truth_phi",
]


def _define_collection(df, prefix, particles, selected, assoc_reco, assoc_mc):
    df = df.Define(
        f"{prefix}_event_thrust",
        "Algorithms::calculate_thrust()("
        f"ReconstructedParticle::get_px({particles}), "
        f"ReconstructedParticle::get_py({particles}), "
        f"ReconstructedParticle::get_pz({particles}))")
    df = df.Define(
        f"{prefix}_candidates",
        "FCCAnalyses::B2GammaGammaBuilder::build("
        f"{particles}, {selected}, {prefix}_event_thrust, " + CPP_CONFIG + ")")
    df = df.Define(
        f"{prefix}_truth",
        "FCCAnalyses::B2GammaGammaTruth::label("
        f"{prefix}_candidates, {particles}, Particle, "
        f"{assoc_reco}, {assoc_mc}, MCParents, {TRUTH_PARENT_PDG})")
    for name in _CAND_SCALARS + _CAND_ARRAYS:
        df = df.Define(f"{prefix}_{name}", f"{prefix}_candidates.{name}")
    for name in _TRUTH_ARRAYS:
        df = df.Define(f"{prefix}_{name}", f"{prefix}_truth.{name}")
    df = df.Define(
        f"{prefix}_photon_response",
        "FCCAnalyses::CaloContainerEmulation::photon_response("
        f"{particles}, {selected}, Particle, {assoc_reco}, {assoc_mc}, false)")
    for name in _PH_SCALARS + _PH_ARRAYS:
        df = df.Define(f"{prefix}_ph_{name}", f"{prefix}_photon_response.{name}")
    return df


def _collection_branches(prefix):
    return ([f"{prefix}_{x}" for x in _CAND_SCALARS + _CAND_ARRAYS + _TRUTH_ARRAYS] +
            [f"{prefix}_ph_{x}" for x in _PH_SCALARS + _PH_ARRAYS])


class RDFanalysis:
    @staticmethod
    def analysers(df):
        df = cce.attach(df, DESIGNS, prefix="calo", eta_max=ETA_MAX)
        df = df.Define("nom_selected_input", "SelectedPhotonIndices.size()")
        df = _define_collection(
            df, "nom", "ReconstructedParticles",
            "SelectedPhotonIndices", "AssocReco", "AssocMC")
        for d in DESIGNS:
            c = cce.columns(d["name"])
            df = _define_collection(
                df, f"emu_{d['name']}", c["particles"], c["selected_photons"],
                c["assoc_reco"], c["assoc_mc"])
        return df

    @staticmethod
    def output():
        cols = ["event_entry", "nom_selected_input"]
        cols += _collection_branches("nom")
        for d in DESIGNS:
            name = d["name"]
            cols += _collection_branches(f"emu_{name}")
            c = cce.columns(name)
            cols += [c[k] for k in (
                "n_reco_photons", "n_unmatched_reco_photons",
                "n_mc_photons", "n_clusters", "n_selected", "n_merged",
                "n_input_selected",
            )]
        return cols
