"""Sum Stage-1 v5 counters (eventsProcessed/eventsSelected, candidate rows, truth matches)."""
import glob, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import uproot, awkward as ak
B = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs"
GLOBS = {
  "zbb": f"{B}/zbb_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zbb_ecm91/chunk_*.root",
  "zcc": f"{B}/zcc_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zcc_ecm91/chunk_*.root",
  "zss": f"{B}/zss_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zss_ecm91/chunk_*.root",
}
for s in ["Lb2LambdaGammaPhysics", "Lb2LambdaGamma", "Lb2LambdaEtaPhysics", "Lb2LambdaPi0Physics"]:
    GLOBS[s] = f"{B}/stage1_v5_forced_modes_1m_20261006/{s}_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root"
want_cands = set(sys.argv[1:])  # samples for which to also count candidate rows
def one(path, cands):
    try:
        with uproot.open(path) as f:
            out = {"proc": int(f["eventsProcessed"].member("fVal")),
                   "sel": int(f["eventsSelected"].member("fVal")),
                   "entries": int(f["events"].num_entries)}
            if cands:
                a = f["events"].arrays(["n_lb", "lb_truth_matched", "lb_energy", "lb_lambda_mass"])
                out["cands"] = int(ak.sum(a.n_lb))
                out["matched"] = int(ak.sum(a.lb_truth_matched == 1))
                reg = (a.lb_energy >= 10.5) & (abs(a.lb_lambda_mass - 1.115683) <= 0.0125)
                out["cands_region"] = int(ak.sum(reg))
                out["matched_region"] = int(ak.sum(reg & (a.lb_truth_matched == 1)))
            return out
    except Exception as e:
        return {"error": f"{path}: {e}"}
res = {}
for name, g in GLOBS.items():
    files = sorted(glob.glob(g))
    with ThreadPoolExecutor(16) as ex:
        rows = list(ex.map(lambda p: one(p, name in want_cands), files))
    bad = [r["error"] for r in rows if "error" in r]
    good = [r for r in rows if "error" not in r]
    tot = {k: sum(r.get(k, 0) for r in good) for k in ("proc", "sel", "entries", "cands", "matched", "cands_region", "matched_region")}
    res[name] = {"glob": g, "files": len(files), "bad": bad, **tot}
    print(name, json.dumps({k: v for k, v in res[name].items() if k not in ("glob",)}), flush=True)
if os.environ.get("OUT"):
    json.dump(res, open(os.environ["OUT"], "w"), indent=1)
