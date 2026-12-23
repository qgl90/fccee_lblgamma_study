"""Unit tests for the Python side of full ECAL container emulation."""
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "analysis" / "studies"))
import calo_container_emulation as cce  # noqa: E402

DESIGN = {
    "name": "example",
    "stochastic": 0.03,
    "constant": 0.005,
    "electronics": 0.002,
    "angular": -1.0,
    "merge_mode": "tower",
    "merge_size": 0.02,
    "threshold_gev": 2.0,
}


def test_columns_match_branches():
    c = cce.columns("example", prefix="calo")
    assert c["particles"] == "calo_particles_example"
    assert c["selected_photons"] == "calo_photons_example"
    assert c["electrons"] == "calo_electrons_example"
    assert c["scenario_particles"] == "ReconstructedParticles_example"
    assert c["scenario_selected_photons"] == "SelectedPhotons_example"
    assert c["scenario_electrons"] == "Electrons_example"
    assert c["scenario_assoc_reco"] == "AssocReco_example"
    assert c["scenario_assoc_mc"] == "AssocMC_example"
    branches = cce.branches([DESIGN], prefix="calo")
    for key in ("particles", "selected_photons", "electrons",
                "assoc_reco", "assoc_mc", "pointing_theta",
                "pointing_valid", "n_mc_photons", "n_clusters",
                "n_selected", "n_merged", "n_electrons"):
        assert c[key] in branches


def test_validate_rejects_bad_designs():
    bad = dict(DESIGN, name="has-dash")
    with pytest.raises(ValueError):
        cce.validate([bad])
    with pytest.raises(ValueError):
        cce.validate([dict(DESIGN, merge_mode="cartesian")])
    with pytest.raises(ValueError):
        cce.validate([dict(DESIGN, merge_size=0.0)])
    with pytest.raises(ValueError):
        cce.validate([dict(DESIGN, efficiency=1.1)])
    with pytest.raises(ValueError):
        cce.validate([dict(DESIGN, angular_model=3)])
    with pytest.raises(ValueError):
        cce.validate([dict(DESIGN, pointing_model=3)])
    assert cce.validate([DESIGN]) == [DESIGN]


def test_expression_carries_design_fields_and_seed():
    ex = cce.expression(dict(DESIGN, name="tower_test"), eta_max=2.8)
    assert ex.startswith("FCCAnalyses::CaloContainerEmulation::rebuild(")
    assert "ReconstructedParticles, Particle, AssocReco, AssocMC" in ex
    assert "SelectedPhotonIndices, ElectronIndices, MCParents, MCDaughters, event_entry" in ex
    assert ", 2.8, 1e+300, 0.0, 1.0, 0, 2250.0, 2500.0, 0, 1)" in ex
    # Per-design acceptance overrides the helper default and angular is disabled.
    ex_acc = cce.expression(dict(DESIGN, name="accept_test", eta_max=2.4), eta_max=3.0)
    assert ", 2.4, " in ex_acc
    assert "-1.0, 0.0, 0.0, 2.4" in ex_acc
    assert ex_acc.endswith(", 0, 2250.0, 2500.0, 0, 1)")
    linked = cce.expression(dict(DESIGN, name="linked_test", truth_pool="linked"))
    assert linked.endswith(", 0, 2250.0, 2500.0, 0, 0)")
    crystal = dict(DESIGN, name="crystal_test", merge_mode="distance",
                   angular=0.0, angular_a=0.78, angular_b=0.68,
                   angular_c=0.07, merge_size=10.0)
    ex2 = cce.expression(crystal, eta_max=3.0)
    assert "1, 10.0" in ex2
    assert "0.78, 0.68, 0.07" in ex2
    assert ex != ex2
    card = dict(DESIGN, name="card_test", threshold_gev=0.2, eta_max=2.4,
                energy_max_gev=50.0, ecal_min_significance=2.0, efficiency=0.99,
                angular_model=2, geometry_r_mm=2200.0, geometry_z_mm=2400.0)
    ex3 = cce.expression(card, eta_max=3.0)
    assert ", 2.4, 50.0, 2.0, 0.99, 2, 2200.0, 2400.0, 0, 1)" in ex3
    card = dict(DESIGN, name="pointing_test", pointing_model=2)
    ex4 = cce.expression(card, eta_max=3.0)
    assert ex4.endswith(", 0, 2250.0, 2500.0, 2, 1)")
