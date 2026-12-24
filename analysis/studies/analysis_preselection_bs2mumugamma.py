"""Native Condor dispatch for the Bs -> mu+ mu- gamma Stage-1 tuples.

Mirrors analysis_preselection_v5.py exactly, swapping in the dimuon
reconstruction module and config. Local lxhtc jobs and local runs land here
with --batch, so the submit-host SAMPLE_RE validation never fires; the
output-eos guard labels production outputs.
"""

import sys
from pathlib import Path
import os

sys.path.insert(0, str(Path(__file__).resolve().parent))

# The base Condor dispatcher imports lb2lambda_gamma_reco at import time,
# and that module requires a Lambda_b config in LB_RECO_CONFIG, while
# bs2mumu_gamma_reco requires the Bs config. Isolate the two imports:
# remember the requested Bs config, satisfy the Lambda import, then repoint.
REPO_ROOT = Path(__file__).resolve().parents[2]
BS_CONFIG = Path(os.environ.get(
    "LB_RECO_CONFIG", REPO_ROOT / "config/bs_reco_v5.json"))
os.environ["LB_RECO_CONFIG"] = str(REPO_ROOT / "config/lb_reco_v5_training.json")

import analysis_preselection_zbb as batch

os.environ["LB_RECO_CONFIG"] = str(BS_CONFIG)
from bs2mumu_gamma_reco import RDFanalysis as _bs_RDFanalysis

batch.CONFIG_PATH = BS_CONFIG

batch._RDFanalysis = _bs_RDFanalysis
import bs2mumu_gamma_reco as _bs_module  # noqa: E402
batch.include_paths = ["bs_candidate_builder.h", "bs_candidate_truth.h",
                       "photon_smearing.h", "calo_emulation.h", "truth_pid.h"] + \
    _bs_module.mva_features.includes(_bs_module.CONFIG) + \
    _bs_module.calo_stage1.includes(_bs_module.SCENARIO)
# FCCAnalyses' initializer reads custom headers from the top-level analysis
# module, not from the delegated batch module.
include_paths = batch.include_paths
batch.DEFAULT_OUTPUT_EOS = (
    "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/"
    "bs_full_condor/stage1_bs2mumugamma")


class Analysis(batch.Analysis):
    def __init__(self, cmdline_args):
        opts, _ = batch.parse_sample_args(cmdline_args)
        if ("stage1_bs" not in opts.output_eos and
                "unused_stage1_v5_eos_tag" not in opts.output_eos):
            raise ValueError(
                "Bs production requires an output-eos containing stage1_bs")
        super().__init__(cmdline_args)
        self.output_dir = f"outputs/{self.sample_name}_stage1_bs2mumugamma_work"
