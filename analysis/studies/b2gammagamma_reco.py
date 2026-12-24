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
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from emulation import calo_container as calo, stage1 as calo_stage1  # noqa: E402
import calo_container_emulation  # noqa: E402
import calo_designs  # noqa: E402
import mva_features  # noqa: E402
import b2gammagamma_pointing  # noqa: E402

processList = {}
analysisName = "b2gammagamma_reco"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4
includePaths = ["b2gammagamma_candidate_builder.h",
                "b2gammagamma_candidate_truth.h",
                "b2gammagamma_pointing.h", "photon_smearing.h",
                "calo_emulation.h", "calo_container_emulation.h",
                "b2gammagamma_preselection.h"]

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = Path(os.environ.get(
    "LB_RECO_CONFIG", REPO_ROOT / "config" / "b2gammagamma_reco_v5.json"))
CONFIG = json.loads(CONFIG_PATH.read_text())
includePaths = includePaths + mva_features.includes(CONFIG)

GG_MASS_MIN = float(CONFIG["gammagamma_mass_min_gev"])
GG_MASS_MAX = float(CONFIG["gammagamma_mass_max_gev"])
REQUIRE_SAME_HEMISPHERE = bool(CONFIG["require_same_hemisphere"])
ORDER_BY_ENERGY = bool(CONFIG.get("order_photons_by_energy", False))
TRUTH_PARENT_PDG = int(os.environ.get(
    "GG_TRUTH_PARENT_PDG", CONFIG.get("truth_parent_pdg_abs", 531)))
# Plug-and-play photon smearing scenarios (truth rebuild; empty by default).
SMEAR_SCENARIOS = CONFIG.get("smearing_scenarios", [])
# Calorimeter-design emulation (calo_emulation.h via calo_designs.py); empty by default.
CALO_DESIGNS = calo_designs.load(CONFIG)
SCENARIO = calo_stage1.scenario(CONFIG)  # whole-event emulation, off by default

# Optional truth-based full-container Stage1 mode (one design per job). The
# design table is frozen independently from config/calo_designs_v3.json so a
# later table edit cannot silently change a production Stage1 sample.
CONTAINER_DESIGN = os.environ.get("GG_CONTAINER_DESIGN") or CONFIG.get("container_design")
CONTAINER_DESIGN_TABLE = Path(os.environ.get(
    "GG_CONTAINER_DESIGN_TABLE",
    CONFIG.get("container_design_table", "config/gg_calo_designs_frozen_20261218.json")))
if not CONTAINER_DESIGN_TABLE.is_absolute():
    CONTAINER_DESIGN_TABLE = REPO_ROOT / CONTAINER_DESIGN_TABLE
CONTAINER_ETA_MAX = float(CONFIG.get("container_eta_max", 3.0))
CONTAINER_DESIGN_ID = None
if CONTAINER_DESIGN and SCENARIO.design:
    raise ValueError("calo_design and GG_CONTAINER_DESIGN (older emulation) cannot be combined")
_CONTAINER_ROW = None
if CONTAINER_DESIGN is not None:
    if CALO_DESIGNS:
        raise ValueError(
            "container_design and candidate-level calo_designs are mutually "
            "exclusive; use calo_designs=[] in a container Stage1 config")
    _design_table = json.loads(CONTAINER_DESIGN_TABLE.read_text())
    _rows = {row["name"]: row for row in _design_table.get("designs", [])}
    if CONTAINER_DESIGN not in _rows:
        raise ValueError(
            f"container_design {CONTAINER_DESIGN!r} not in {CONTAINER_DESIGN_TABLE}")
    _CONTAINER_ROW = calo_container_emulation.validate([_rows[CONTAINER_DESIGN]])[0]
    CONTAINER_DESIGN_ID = list(_rows).index(CONTAINER_DESIGN)

# Optional rectangular preselection (truth-blind). It is supported for the
# container-emulated single-design path and for the plain nominal path only;
# candidate-level multi-design rows have different mass columns and must be
# handled explicitly in a later named scenario.
_PRESELECTION_PATH = CONFIG.get("preselection_config")
PRESELECTION = None
if _PRESELECTION_PATH:
    if CALO_DESIGNS:
        raise ValueError(
            "preselection_config requires container_design or no calo_designs")
    if not mva_features.enabled(CONFIG):
        raise ValueError(
            "preselection_config requires mva_features=true for the isolation columns")
    _pp = Path(_PRESELECTION_PATH)
    if not _pp.is_absolute():
        _pp = REPO_ROOT / _pp
    PRESELECTION = json.loads(_pp.read_text())


def _preselection_parameters(design_name="nominal"):
    cfg = PRESELECTION or {}
    mw = cfg.get("mass_window_gev", {})
    mass = mw.get("by_design", {}).get(
        design_name, mw.get("default", [4.6, 6.0]))
    cuts = cfg.get("cuts", {})
    return {
        "mass_min": float(mass[0]),
        "mass_max": float(mass[1]),
        "photon1_energy_min": float(cuts.get("photon1_energy_min_gev", 0.0)),
        "photon2_energy_min": float(cuts.get("photon2_energy_min_gev", 0.0)),
        "opening_angle_max": float(cuts.get("opening_angle_max_rad", 1e9)),
        "delta_e_min": float(cuts.get("delta_e_min_gev", -1e9)),
        "iso_g1_all_e_max": float(cuts.get("iso_g1_all_e_max_gev", 1e9)),
        "iso_g2_all_e_max": float(cuts.get("iso_g2_all_e_max_gev", 1e9)),
        "ft_B_other_min": float(cuts.get("ft_B_other_min", -1.0)),
    }


def _preselection_expression(design_name="nominal"):
    p = _preselection_parameters(design_name)
    args = [
        "gg_mass", "gg_photon1_energy", "gg_photon2_energy",
        "gg_opening_angle", "gg_mva_delta_e", "gg_mva_iso_g1_all_e",
        "gg_mva_iso_g2_all_e", "gg_ft_B_other",
        repr(p["mass_min"]), repr(p["mass_max"]),
        repr(p["photon1_energy_min"]), repr(p["photon2_energy_min"]),
        repr(p["opening_angle_max"]), repr(p["delta_e_min"]),
        repr(p["iso_g1_all_e_max"]), repr(p["iso_g2_all_e_max"]),
        repr(p["ft_B_other_min"]),
    ]
    return "FCCAnalyses::B2GammaGammaPreselection::mask(" + ", ".join(args) + ")"

for _sc in SMEAR_SCENARIOS:
    if not isinstance(_sc.get("name"), str) or not _sc["name"].isalnum():
        raise ValueError(f"Invalid smearing scenario name: {_sc}")
if not (GG_MASS_MIN < GG_MASS_MAX and
        isinstance(REQUIRE_SAME_HEMISPHERE, bool)):
    raise ValueError(f"Invalid Bs gamma gamma config: {CONFIG_PATH}")


def cpp_config():
    return ("FCCAnalyses::B2GammaGammaBuilder::Config{" +
            f"{GG_MASS_MIN!r}, {GG_MASS_MAX!r}, "
            f"{'true' if REQUIRE_SAME_HEMISPHERE else 'false'}, "
            f"{'true' if ORDER_BY_ENERGY else 'false'}" + "}")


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


def build_dataframe(df, config_expression, filter_empty_candidates=True,
                    container_design=None, view=None):
    """Attach candidates and post-build truth labels.

    If ``container_design`` is set, all downstream steps read the rebuilt
    photon collection from :mod:`calo_container_emulation` (the caller must
    have run ``calo_container_emulation.attach`` for that design) instead of
    the input Delphes ``ReconstructedParticles`` and ``Photon#0.index``.
    Candidate-level ``calo_designs`` and MVA features remain tied to the raw
    collection and are rejected in this mode.
    """
    if container_design is not None:
        if CALO_DESIGNS:
            raise ValueError(
                "container_design and candidate-level calo_designs are "
                "mutually exclusive; use calo_container_emulation.attach")
        # mva_features is applied below with the scenario particle collection;
        # flavour tagging still uses the input tracker/jets.
        df = calo_container_emulation.ensure_aliases(df)
        c = calo_container_emulation.columns(container_design)
        particles = c["scenario_particles"]
        selected = c["scenario_selected_photons"]
        assoc_reco = c["scenario_assoc_reco"]
        assoc_mc = c["scenario_assoc_mc"]
    else:
        if view is None:
            df, view = calo.attach(df, None)
        particles, selected = view.particles, view.photons
        assoc_reco, assoc_mc = view.assoc_reco, view.assoc_mc

    df = df.Define(
        "EventThrust",
        "Algorithms::calculate_thrust()("
        f"ReconstructedParticle::get_px({particles}), "
        f"ReconstructedParticle::get_py({particles}), "
        f"ReconstructedParticle::get_pz({particles}))")
    df = df.Define(
        "InputSelection",
        "FCCAnalyses::B2GammaGammaBuilder::inspect("
        f"{particles}, {selected})")
    df = df.Define("input_n_photons", "InputSelection.n_photons")
    df = df.Filter("input_n_photons >= 2", "at least two selected photons")
    df = df.Define(
        "candidates",
        "FCCAnalyses::B2GammaGammaBuilder::build("
        f"{particles}, {selected}, "
        "EventThrust, " + config_expression + ")")
    df = df.Define("candidate_truth",
                   "FCCAnalyses::B2GammaGammaTruth::label("
                   f"candidates, {particles}, Particle, "
                   f"{assoc_reco}, {assoc_mc}, MCParents, " +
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
    if container_design is None:
        df = calo_designs.attach(df, CALO_DESIGNS, "emulate_gg", "gg")
    df = b2gammagamma_pointing.attach(df, container_design, view)
    if filter_empty_candidates:
        df = df.Filter("n_gg > 0", "at least one diphoton candidate")
    # MVA training features (off unless mva_features is set), after the candidate filter.
    if mva_features.enabled(CONFIG):
        df = mva_features.attach(df, CONFIG, "gg",
                                 particles=particles,
                                 tag_particles=(calo_stage1.tag_particles(SCENARIO, view) if view
                                                else "ReconstructedParticles"))
    return df


class RDFanalysis:
    @staticmethod
    def analysers(df):
        if CONTAINER_DESIGN is not None:
            df = calo_container_emulation.attach(
                df, [_CONTAINER_ROW], prefix="calo", eta_max=CONTAINER_ETA_MAX)
            df = df.Define("gg_container_design_id", str(CONTAINER_DESIGN_ID))
            df = build_dataframe(df, CPP_CONFIG, container_design=CONTAINER_DESIGN)
        else:
            df, view = calo_stage1.attach(df, SCENARIO)
            df = build_dataframe(df, CPP_CONFIG, view=view)
        if PRESELECTION is not None:
            df = df.Define(
                "gg_presel_pass",
                _preselection_expression(CONTAINER_DESIGN or (SCENARIO.design or {}).get("name", "nominal")))
            df = df.Filter(
                "FCCAnalyses::B2GammaGammaPreselection::any(gg_presel_pass)",
                "candidate passes B2gg rectangular preselection")
        return df

    @staticmethod
    def output():
        branches = (
            ["event_entry"] + _COUNTS + _GG + _TRUTH +
            list(b2gammagamma_pointing.BRANCHES) +
            [f"gg_mass_smear_{sc['name']}" for sc in SMEAR_SCENARIOS] +
            calo_designs.branches(CALO_DESIGNS, "gg") +
            mva_features.branches(CONFIG, "gg") + calo_stage1.branches(SCENARIO))
        if CONTAINER_DESIGN is not None:
            branches = branches + ["gg_container_design_id"]
        if PRESELECTION is not None:
            branches = branches + ["gg_presel_pass"]
        return branches
