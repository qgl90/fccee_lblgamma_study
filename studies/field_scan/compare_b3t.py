"""Paired 2 T vs 3 T comparison (IDEA card, B only changed) on identical generated events.

Usage: python studies/field_scan/compare_b3t.py [--out outputs/studies/field_b3t_pilot/compare_b3t.json]
Inputs: Stage 0 + Stage 1 of field_b3t_pilot(_mumu) (3 T) and the 2 T chunk 0 of the same seeds.
Two event sets: "all" = the first 1000 generated events of each sample (statistically independent
beyond the identical prefix, denominator 1000 each) and "paired" = only events whose generated MC
record (Particle.momentum.x) is identical in both. The signal conjugate choice and EvtGen decay share
a random stream with Delphes, so the two runs diverge after a few hundred events.
Stage 1 for 3 T uses the field-aware FCCAnalyses (FCCANA_BZ=3); "2T_patch" is the same build at 2 T
and must reproduce the production 2 T tuple exactly (closure). Truth labels are read after candidate building, never as a cut
on the candidate list itself; resolution numbers use truth-matched candidates only.
"""
import argparse, json
import numpy as np, uproot, awkward as ak

LB0 = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks/Lb2LambdaGammaPhysics_nev1000000_chunk0_IDEA_edm4hep.root"
CASES = {
    "lb2lgamma": dict(
        s0={"2T": LB0, "3T": "outputs/studies/field_b3t_pilot/stage0/lb2lgamma_b3t/chunks/lb2lgamma_b3t_nev1000_chunk0_IDEA_edm4hep.root"},
        s1={"2T": "outputs/studies/lbgamma_v5_calo_100k/stage1/signal_physics/chunk_0.root",
            "3T": "outputs/studies/field_b3t_bzfix_lb/stage1/lb_b3t/chunk_0.root",
            "2T_patch": "outputs/studies/field_b3t_bzfix_lb/stage1/lb_b2t_patch/chunk_0.root"},
        p="lb", masses={"lb_mass": (5.0, 6.2), "lb_lambda_mass": (1.10, 1.13)},
        flows=["n_lambdas_mass_window", "n_lambdas_fit_valid", "n_lambdas_fit_good", "n_lambdas", "n_lb_before_mass_window", "n_lb"],
        charged=(2212, 211)),
    "bs2mumugamma": dict(
        s0={"2T": "outputs/studies/bs2mumugamma_v5_q2scan_100k/stage0/bs2mumugamma_phsp/chunks/bs2mumugamma_phsp_nev100000_chunk0_IDEA_edm4hep.root",
            "3T": "outputs/studies/field_b3t_pilot_mumu/stage0/bs2mumugamma_b3t/chunks/bs2mumugamma_b3t_nev1000_chunk0_IDEA_edm4hep.root"},
        s1={"2T": "outputs/studies/bmumugamma_v5_calo_100k/stage1/bs2mumugamma/chunk_0.root",
            "3T": "outputs/studies/field_b3t_bzfix_mumu/stage1/bs_b3t/chunk_0.root",
            "2T_patch": "outputs/studies/field_b3t_bzfix_mumu/stage1/bs_b2t_patch/chunk_0.root"},
        p="bs", masses={"bs_mass": (4.8, 6.0), "bs_dimuon_mass": (0.0, 5.5)},
        flows=["n_dimuons_fit_valid", "n_dimuons_fit_good", "n_dimuons", "n_bs_before_mass_window", "n_bs"],
        charged=(13,)),
}
N = 1000


def width(v):
    if len(v) < 5:
        return None
    q = np.percentile(v, [16, 50, 84])
    return {"n": int(len(v)), "median": float(q[1]), "half68": float((q[2] - q[0]) / 2)}


def identical_events(a, b):
    br = "Particle/Particle.momentum.x"
    A = uproot.open(a)["events"].arrays([br], entry_stop=N)[br]
    B = uproot.open(b)["events"].arrays([br], entry_stop=N)[br]
    return np.array([len(A[i]) == len(B[i]) and np.array_equal(ak.to_numpy(A[i]), ak.to_numpy(B[i])) for i in range(N)])


def summarise(f, c, keep):
    t = uproot.open(f)["events"]
    p = c["p"]
    cols = ["event_entry", f"{p}_truth_matched", "reco_p", "reco_mc_p", "reco_mc_pdg"] + list(c["masses"]) + c["flows"]
    a = t.arrays(cols)
    sel = (a.event_entry < N)
    a = a[sel]
    a = a[keep[ak.to_numpy(a.event_entry)]]
    tm = a[f"{p}_truth_matched"] == 1
    out = {"events_with_candidate": int(ak.sum(ak.num(a[f"{p}_mass"]) > 0)),
           "events_with_truth_matched": int(ak.sum(ak.any(tm, axis=1))),
           "candidates": int(ak.sum(ak.num(a[f"{p}_mass"]))),
           "truth_matched_candidates": int(ak.sum(tm)),
           "cutflow_events_ge1": {k: int(ak.sum(a[k] > 0)) for k in c["flows"]}}
    for m, (lo, hi) in c["masses"].items():
        v = ak.to_numpy(ak.flatten(a[m][tm]))
        out[f"{m}_truth_matched"] = width(v[(v > lo) & (v < hi)])
    pdg = abs(a.reco_mc_pdg)
    ch = np.zeros_like(ak.to_numpy(ak.flatten(pdg)), dtype=bool)
    for q in c["charged"]:
        ch |= ak.to_numpy(ak.flatten(pdg)) == q
    rp, mp = ak.to_numpy(ak.flatten(a.reco_p)), ak.to_numpy(ak.flatten(a.reco_mc_p))
    good = ch & (mp > 0)
    out["charged_dp_over_p"] = width((rp[good] - mp[good]) / mp[good])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="outputs/studies/field_b3t_bzfix_lb/compare_b3t.json")
    args = ap.parse_args()
    res = {"note": __doc__.strip().splitlines()[0], "events_considered": N}
    for name, c in CASES.items():
        keep = identical_events(c["s0"]["2T"], c["s0"]["3T"])
        r = {"identical_generated_events": int(keep.sum()), "inputs": {"stage0": c["s0"], "stage1": c["s1"]}}
        allev = np.ones(N, dtype=bool)
        for f in ("2T", "3T"):
            r[f] = {"all": summarise(c["s1"][f], c, allev), "paired": summarise(c["s1"][f], c, keep)}
        m = c["p"] + "_mass"
        x = uproot.open(c["s1"]["2T"])["events"].arrays(["event_entry", m])
        y = uproot.open(c["s1"]["2T_patch"])["events"].arrays(["event_entry", m])
        x = x[x.event_entry < N]
        r["closure_2T_patch_identical"] = bool(len(x) == len(y) and ak.all(x.event_entry == y.event_entry)
                                              and np.array_equal(ak.to_numpy(ak.flatten(x[m])), ak.to_numpy(ak.flatten(y[m]))))
        res[name] = r
    with open(args.out, "w") as fh:
        json.dump(res, fh, indent=1)
    for name in CASES:
        r = res[name]
        print(f"== {name}: identical generated events {r['identical_generated_events']}, closure {r['closure_2T_patch_identical']}")
        for sel in ("all", "paired"):
            print(f" -- {sel}")
            for k in r["2T"][sel]:
                print(f"  {k:30s} 2T {json.dumps(r['2T'][sel][k])}\n  {'':30s} 3T {json.dumps(r['3T'][sel][k])}")


if __name__ == "__main__":
    main()
