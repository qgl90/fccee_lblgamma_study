"""Recover only the failed Bs→K*γ Stage-0 chunks using their original seeds."""
from pathlib import Path
import shlex


REPO = Path(__file__).resolve().parents[2]
TASK = {
    "name": "bkstgamma_bs_recovery",
    "command": f'LB_DELPHES_OUTPUT_DIR="$PWD" LB_PRODUCTION_LOG_DIR="$PWD/logs" '
               f'bash {shlex.quote(str(REPO / "scripts/condor_stage0_worker.sh"))} {{args}}',
    "accounting_group": "group_u_FCC.local_gen",
    "flavour": "longlunch",
    "request_memory": "4 GB",
    "request_disk": "2 GB",
    "output_dir": "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bkstgamma_bs_recovery/stage0",
    "eos_type": "eoslhcb",
    "env": {"LB_DECAY_FILE": "evtgen/Bs2KstGamma.dec", "LB_SIGNAL_PDG": "531", "LB_SIGNAL_ALIAS": "Bs0_SIGNAL",
            "LB_PYTHIA_CARD": "cards/p8_ee_Zbb_ecm91_EVTGEN.cmd", "LB_DELPHES_CARD": "cards/card_IDEA.tcl",
            "LB_EDM4HEP_CARD": "cards/edm4hep_IDEA.tcl"},
}


def jobs(args):
    for chunk in range(77, 93):
        stem = f"bs2kstgamma_nev100000_chunk{chunk}"
        root = f"chunks/{stem}_IDEA_edm4hep.root"
        log = f"logs/{stem}.production.log"
        yield {"id": f"bs2kstgamma_chunk{chunk}", "args": ["bs2kstgamma", chunk, 84201+chunk, 1000, 100000],
               "stage_out": [[f, f"{TASK['output_dir']}/bs2kstgamma/{f}"] for f in (root, log)]}
