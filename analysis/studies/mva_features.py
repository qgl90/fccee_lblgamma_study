"""MVA training features for the B(s) -> mu mu gamma, B -> K*0 gamma and B(s) -> gamma gamma chains.

Enabled by ``"mva_features": true`` in a reco config (default false, so the existing outputs
are unchanged). Per candidate it defines ``<prefix>_mva_<feature>`` from mva_features.h
(kinematics, pointing, isolation in a Delta R = 0.2 cone around the photon(s) and the
charged system, Z closure, hemisphere multiplicities), the slot-mapped vertex quantities
(chi2, flight distance and significance, track d0 significances) and the Weaver
flavour-tagging scores of the associated and other jet, ``<prefix>_ft_<label>_associated``
and ``<prefix>_ft_<label>_other``. The feature list with definitions and units is
config/mva_features_v1.json.
"""
import re

FIELDS_F = ("b_eta", "b_p", "gamma1_eta", "gamma2_eta", "pointing_cos", "iso_g1_all_e", "iso_g2_all_e",
            "iso_c_charged_e", "delta_e", "delta_p")
FIELDS_I = ("iso_g1_all_n", "iso_g2_all_n", "iso_c_charged_n", "n_same_hemi", "n_opp_hemi")
PV = ("VertexingUtils::get_VertexData(PrimaryVertexObject).position.x",
      "VertexingUtils::get_VertexData(PrimaryVertexObject).position.y",
      "VertexingUtils::get_VertexData(PrimaryVertexObject).position.z")


def _spec(prefix):
    c = "candidates."
    if prefix == "bs":
        return dict(b=("bs_px", "bs_py", "bs_pz", "bs_energy"), n=c + "bs_mass.size()",
                    members=(c + "bs_muplus_index", c + "bs_muminus_index", c + "bs_photon_index"),
                    g=(c + "bs_photon_index", None), slot=c + "bs_dimuon_slot",
                    charged=("dimuon_px", "dimuon_py", "dimuon_pz"), sv=("dimuon_vertex_x", "dimuon_vertex_y", "dimuon_vertex_z"),
                    slot_fields={"vertex_chi2": "dimuon_vertex_chi2", "flight_xyz": "dimuon_flight_xyz",
                                 "flight_xyz_sig": "dimuon_flight_xyz_sig", "track1_d0sig": "dimuon_muplus_d0sig",
                                 "track2_d0sig": "dimuon_muminus_d0sig"})
    if prefix == "bk":
        return dict(b=("bk_px", "bk_py", "bk_pz", "bk_energy"), n=c + "bk_mass.size()",
                    members=(c + "bk_kaon_index", c + "bk_pion_index", c + "bk_photon_index"),
                    g=(c + "bk_photon_index", None), slot=c + "bk_kst_slot",
                    charged=("kst_px", "kst_py", "kst_pz"), sv=("kst_vertex_x", "kst_vertex_y", "kst_vertex_z"),
                    slot_fields={"vertex_chi2": "kst_vertex_chi2", "flight_xyz": "kst_flight_xyz",
                                 "flight_xyz_sig": "kst_flight_xyz_sig", "track1_d0sig": "kst_kaon_d0sig",
                                 "track2_d0sig": "kst_pion_d0sig"})
    if prefix == "bp":  # Bs -> phi gamma: candidates of the K* gamma builder, output columns bp_*
        return dict(_spec("bk"), b=("bp_px", "bp_py", "bp_pz", "bp_energy"))
    if prefix == "gg":
        return dict(b=("gg_px", "gg_py", "gg_pz", "gg_energy"), n=c + "gg_mass.size()",
                    members=(c + "gg_photon1_index", c + "gg_photon2_index", None),
                    g=(c + "gg_photon1_index", c + "gg_photon2_index"), slot=None, charged=None, sv=None, slot_fields={})
    raise ValueError(prefix)


def enabled(config):
    return bool(config.get("mva_features", False))


def includes(config):
    return ["mva_features.h", "flavour_tagging_v5.h"] if enabled(config) else []


def _ensure_pv(df):
    cols = [str(x) for x in df.GetColumnNames()]
    if "PrimaryVertexObject" not in cols:
        df = (df.Define("PrimaryTracks", "VertexFitterSimple::get_PrimaryTracks("
                        "EFlowTrack_1, true, 4.5, 20e-3, 300, 0., 0., 0.)")
                .Define("PrimaryVertexObject", "VertexFitterSimple::VertexFitter_Tk("
                        "1, PrimaryTracks, true, 4.5, 20e-3, 300, 0., 0., 0., false)"))
    return df


def _flavour_tagging(df, prefix, b, tag_particles):
    """Weaver two-jet tagging as in flavour_tagging_v5, with candidate columns of this chain."""
    import flavour_tagging_v5 as ft  # lazy: loads the FastJet / ONNX helpers only when enabled
    from addons.ONNXRuntime.jetFlavourHelper import JetFlavourHelper
    from addons.FastJet.jetClusteringHelper import ExclusiveJetClusteringHelper
    from examples.FCCee.weaver.config import collections
    collections = dict(collections, PFParticles=tag_particles)
    clusterer = ExclusiveJetClusteringHelper(collections["PFParticles"], ft.NJETS, ft.TAG)
    df = clusterer.define(df)
    df = (df.Define("mva_ft_primary_vertex_data", "VertexingUtils::get_VertexData(PrimaryVertexObject)")
            .Define("mva_ft_primary_vertex", "TLorentzVector(mva_ft_primary_vertex_data.position.x, "
                    "mva_ft_primary_vertex_data.position.y, mva_ft_primary_vertex_data.position.z, 0.)"))
    tagger = JetFlavourHelper(collections, clusterer.jets, clusterer.constituents, ft.TAG)
    tagger.definition[f"pv{tagger.tag}"] = "mva_ft_primary_vertex"
    df = tagger.define(df)
    df = tagger.inference(str(ft.PREPROCESSING), str(ft.MODEL), df)
    branches = []
    for score in tagger.scores:
        label = re.sub(r"[^A-Za-z0-9_]+", "_", score).strip("_").replace("recojet_is", "").replace(f"_{ft.TAG}", "")
        args = f"{b[0]}, {b[1]}, {b[2]}, jet_theta_{ft.TAG}, jet_phi_{ft.TAG}, {score}"
        for kind, fn in (("associated", "associated_score"), ("other", "other_jet_max_score")):
            name = f"{prefix}_ft_{label}_{kind}"
            df = df.Define(name, f"FCCAnalyses::FlavourTaggingV5::{fn}({args})")
            branches.append(name)
    return df, branches


_BRANCHES = {}


def attach(df, config, prefix, ecm=91.188, cone=0.2,
           particles="ReconstructedParticles", tag_particles="ReconstructedParticles"):
    """Attach MVA features for one candidate collection.

    The optional ``particles`` column lets the container-emulation path
    evaluate isolation and hemisphere multiplicity on a rebuilt collection
    while keeping the tracker/PV and flavour-tag collections consistent with
    the input sample. ``tag_particles`` is what the flavour tagger reads.
    """
    if not enabled(config):
        return df
    s = _spec(prefix)
    df = _ensure_pv(df)
    n = s["n"]
    neg = f"ROOT::VecOps::RVec<int>({n}, -1)"
    zero = f"ROOT::VecOps::RVec<float>({n}, 0.f)"
    miss = f"ROOT::VecOps::RVec<float>({n}, -999.f)"
    names = []
    if s["slot"]:
        for out, col in s["slot_fields"].items():
            df = df.Define(f"{prefix}_mva_{out}", f"FCCAnalyses::MVAFeatures::take(candidates.{col}, {s['slot']})")
            names.append(f"{prefix}_mva_{out}")
        charged = [f"FCCAnalyses::MVAFeatures::take(candidates.{x}, {s['slot']})" for x in s["charged"]]
        sv = [f"FCCAnalyses::MVAFeatures::take(candidates.{x}, {s['slot']})" for x in s["sv"]]
    else:
        charged, sv = [zero] * 3, [miss] * 3
    mem = [m if m else neg for m in s["members"]]
    g = [x if x else neg for x in s["g"]]
    df = df.Define(f"mva_{prefix}", f"FCCAnalyses::MVAFeatures::compute({particles}, EventThrust, "
                   + ", ".join(s["b"]) + ", " + ", ".join(mem) + ", " + ", ".join(g) + ", " + ", ".join(charged) + ", "
                   + ", ".join(sv) + ", " + ", ".join(PV) + f", {cone!r}, {ecm!r})")
    for f in FIELDS_F + FIELDS_I:
        df = df.Define(f"{prefix}_mva_{f}", f"mva_{prefix}.{f}")
        names.append(f"{prefix}_mva_{f}")
    df, ftb = _flavour_tagging(df, prefix, s["b"], tag_particles)
    _BRANCHES[prefix] = names + ftb
    return df


def branches(config, prefix):
    if not enabled(config):
        return []
    if prefix not in _BRANCHES:
        raise RuntimeError("mva_features.attach() must run before branches()")
    return list(_BRANCHES[prefix])
