"""Native Condor / lxhtc dispatch for the B(s) -> K*0 gamma Stage-1 tuples.

Same structure as analysis_preselection_bs2mumugamma.py: the shared batch
dispatcher imports the Lambda_b module at import time, so LB_RECO_CONFIG is
pointed at the Lambda_b config for that import and then back at the K* gamma one.
"""

import sys
from pathlib import Path
import os

sys.path.insert(0, str(Path(__file__).resolve().parent))

REPO_ROOT = Path(__file__).resolve().parents[2]
BK_CONFIG = Path(os.environ.get("LB_RECO_CONFIG", REPO_ROOT / "config/bkstgamma_reco_v5_calo_designs.json"))
os.environ["LB_RECO_CONFIG"] = str(REPO_ROOT / "config/lb_reco_v5_training.json")

import analysis_preselection_zbb as batch

os.environ["LB_RECO_CONFIG"] = str(BK_CONFIG)
from bkstgamma_reco import RDFanalysis as _bk_RDFanalysis
from bkstgamma_reco import includePaths as _BK_INCLUDE

batch.CONFIG_PATH = BK_CONFIG
batch._RDFanalysis = _bk_RDFanalysis
batch.include_paths = list(_BK_INCLUDE)
include_paths = batch.include_paths
batch.DEFAULT_OUTPUT_EOS = (
    "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/bsmumugamma/outputs/bs_full_condor/stage1_bkstgamma")


class Analysis(batch.Analysis):
    def __init__(self, cmdline_args):
        opts, _ = batch.parse_sample_args(cmdline_args)
        if "stage1_bkst" not in opts.output_eos and "unused_stage1_v5_eos_tag" not in opts.output_eos:
            raise ValueError("K* gamma production requires an output-eos containing stage1_bkst")
        super().__init__(cmdline_args)
        self.output_dir = f"outputs/{self.sample_name}_stage1_bkstgamma_work"
