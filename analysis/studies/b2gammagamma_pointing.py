"""Stage-1 photon-pointing columns for B(s) -> gamma gamma.

Reads either the truth-based container-emulator pointing arrays (scenario
suffix) or the Delphes PR226 Cluster pointing fields (EFlowPhoton clusters for
a card sample converted with the official k4SimDelphes pointing mapping).
All columns are candidate rows, aligned with the other ``gg_*`` branches.
"""
import calo_container_emulation as cce

FIELDS = (
    "gg_pointing_valid",
    "gg_photon1_pointing_valid", "gg_photon2_pointing_valid",
    "gg_mass_pointing", "gg_pointing_opening_angle",
    "gg_photon1_pointing_theta", "gg_photon1_pointing_phi",
    "gg_photon1_pointing_sigma_theta", "gg_photon1_pointing_sigma_phi",
    "gg_photon1_pointing_reco_angle_mrad",
    "gg_photon1_pointing_ip3d_mm", "gg_photon1_pointing_ipxy_mm",
    "gg_photon1_pointing_hit_x_mm", "gg_photon1_pointing_hit_y_mm",
    "gg_photon1_pointing_hit_z_mm",
    "gg_photon2_pointing_theta", "gg_photon2_pointing_phi",
    "gg_photon2_pointing_sigma_theta", "gg_photon2_pointing_sigma_phi",
    "gg_photon2_pointing_reco_angle_mrad",
    "gg_photon2_pointing_ip3d_mm", "gg_photon2_pointing_ipxy_mm",
    "gg_photon2_pointing_hit_x_mm", "gg_photon2_pointing_hit_y_mm",
    "gg_photon2_pointing_hit_z_mm",
)
BRANCHES = FIELDS


def _invalid_arrays():
    return (
        "FCCAnalyses::B2GammaGammaPointing::from_arrays("
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<float>(ReconstructedParticles.size(), -999.f), "
        "ROOT::VecOps::RVec<int>(ReconstructedParticles.size(), 0))"
    )


def attach(df, container_design=None, view=None):
    if container_design is not None or (view is not None and view.design):
        # both emulations name their pointing columns calo_<field>_<design>
        c = cce.columns(container_design or view.design)
        expr = (
            "FCCAnalyses::B2GammaGammaPointing::from_arrays("
            f"{c['pointing_theta']}, {c['pointing_phi']}, "
            f"{c['pointing_sigma_theta']}, {c['pointing_sigma_phi']}, "
            f"{c['pointing_hit_x']}, {c['pointing_hit_y']}, "
            f"{c['pointing_hit_z']}, {c['pointing_valid']})"
        )
    else:
        cols = [str(x) for x in df.GetColumnNames()]
        if ("EFlowPhoton" in cols and "ReconstructedParticles#0.index" in cols
                and "ReconstructedParticles#0.collectionID" in cols):
            if "RecoClusterIndex" not in cols:
                df = df.Alias("RecoClusterIndex", "ReconstructedParticles#0.index")
            if "RecoClusterCollectionID" not in cols:
                df = df.Alias("RecoClusterCollectionID",
                              "ReconstructedParticles#0.collectionID")
            expr = (
                "FCCAnalyses::B2GammaGammaPointing::from_clusters("
                "ReconstructedParticles, EFlowPhoton, RecoClusterIndex, "
                "RecoClusterCollectionID)"
            )
        else:
            expr = _invalid_arrays()
    df = df.Define("gg_pointing_arrays", expr)
    df = df.Define(
        "gg_pointing",
        "FCCAnalyses::B2GammaGammaPointing::label(candidates, gg_pointing_arrays)")
    for name, branch in zip(FIELDS, BRANCHES):
        df = df.Define(branch, "gg_pointing." + name)
    return df
