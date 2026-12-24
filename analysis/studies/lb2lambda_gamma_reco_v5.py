"""v5: v4 candidate selection plus reconstructed-PV Weaver jet-tag outputs."""

import sys
from pathlib import Path
import os

sys.path.insert(0, str(Path(__file__).resolve().parent))

from lb2lambda_gamma_reco_v4 import RDFanalysis as V4
from lb2lambda_gamma_reco_v4 import includePaths as V4_INCLUDE_PATHS
from lb2lambda_gamma_reco import build_dataframe, CPP_CONFIG, attach_smearing
from lb2lambda_gamma_reco import attach_calo, calo_branches, SMEAR_SCENARIOS, CONFIG
from lb2lambda_gamma_reco import SCENARIO, calo_stage1
import truth_pid
from observables_stage1 import attach as attach_observables
from photon_pointing_stage1 import attach as attach_pointing
from flavour_tagging_v5 import attach as attach_flavour_tagging
from flavour_tagging_v5 import output_branches as flavour_tagging_branches

analysisName = "lb2lambda_gamma_reco_v5"
outputDir = os.environ.get("LB_STAGE1_OUTPUT_DIR", "outputs/analysis/studies")
nCPUS = 4
includePaths = list(V4_INCLUDE_PATHS) + ["flavour_tagging_v5.h", "photon_smearing.h", "calo_emulation.h", "truth_pid.h"]
MIN_LB_ENERGY_GEV = float(os.environ.get("LB_V5_MIN_LB_ENERGY_GEV", "10.5"))
_ENERGY_BRANCH = "flavtag_v5_n_candidate_energy_pass"


class RDFanalysis:
    @staticmethod
    def analysers(df):
        # Match v4 exactly through candidate building. Apply the known
        # training energy gate before truth labels and offline observables.
        df, view = calo_stage1.attach(df, SCENARIO)
        df = build_dataframe(
            df, CPP_CONFIG, with_vertices=True, filter_min_photons=1,
            filter_empty_candidates=True,
            filter_min_lb_energy_gev=MIN_LB_ENERGY_GEV, view=view)
        df = attach_observables(df, view.particles, view.photons)
        df = attach_pointing(df, view.particles)
        df = attach_flavour_tagging(df, calo_stage1.tag_particles(SCENARIO, view))
        return truth_pid.attach(attach_calo(attach_smearing(df)), CONFIG, "lb", view)

    @staticmethod
    def output():
        return list(dict.fromkeys(
            V4.output() + [_ENERGY_BRANCH] + flavour_tagging_branches() +
            [f"lb_mass_smear_{sc['name']}" for sc in SMEAR_SCENARIOS] + calo_branches() +
            truth_pid.branches(CONFIG, "lb")))
