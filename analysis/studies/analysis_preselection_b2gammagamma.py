"""Native Condor / lxhtc dispatch for the Bs -> gamma gamma Stage-1 tuples.

Same structure as analysis_preselection_bs2mumugamma.py: the shared batch
dispatcher imports the Lambda_b module at import time, so the LB_RECO_CONFIG
import dance is needed to satisfy it before reading the gg config.
"""

import sys
from pathlib import Path
import os

sys.path.insert(0, str(Path(__file__).resolve().parent))

REPO_ROOT = Path(__file__).resolve().parents[2]
GG_CONFIG = Path(os.environ.get(
    "LB_RECO_CONFIG", REPO_ROOT / "config/b2gammagamma_reco_v5.json"))
os.environ["LB_RECO_CONFIG"] = str(REPO_ROOT / "config/lb_reco_v5_training.json")

import analysis_preselection_zbb as batch

os.environ["LB_RECO_CONFIG"] = str(GG_CONFIG)
from b2gammagamma_reco import RDFanalysis as _gg_RDFanalysis

batch.CONFIG_PATH = GG_CONFIG
batch._RDFanalysis = _gg_RDFanalysis
import b2gammagamma_reco as _gg_module  # noqa: E402
batch.include_paths = ["b2gammagamma_candidate_builder.h",
                       "b2gammagamma_candidate_truth.h",
                       "b2gammagamma_pointing.h", "photon_smearing.h",
                       "calo_emulation.h", "calo_container_emulation.h",
                       "b2gammagamma_preselection.h"] + \
    _gg_module.mva_features.includes(_gg_module.CONFIG) + \
    _gg_module.calo_stage1.includes(_gg_module.SCENARIO)
include_paths = batch.include_paths
batch.DEFAULT_OUTPUT_EOS = (
    "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/bsmumugamma/outputs/"
    "bs_full_condor/stage1_b2gammagamma")


class Analysis(batch.Analysis):
    def __init__(self, cmdline_args):
        opts, _ = batch.parse_sample_args(cmdline_args)
        if ("stage1_b2" not in opts.output_eos and
                "unused_stage1_v5_eos_tag" not in opts.output_eos):
            raise ValueError(
                "gamma gamma production requires an output-eos containing stage1_b2")
        super().__init__(cmdline_args)
        self.output_dir = f"outputs/{self.sample_name}_stage1_b2gammagamma_work"
