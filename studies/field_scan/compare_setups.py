"""Detector-setup comparison on signal modes (config/studies/delphes_setups_{lb,mumu}.yaml).

Usage: myenv/bin/python studies/field_scan/compare_setups.py [--out outputs/studies/delphes_setups_lb/compare_setups.json]

Setups (1000 generated events each, same seed; not event-by-event identical across cards, so the
comparison is statistical, binomial errors quoted):
  s0_original     key4hep 2023-04-08 Delphes 3.5.1pre05 + cards/card_IDEA.tcl (production chunk 0, events < 1000)
  s1_new_ourcard  Delphes PR #226 + our IDEA card                    (Delphes code change only)
  s2_new_ourb3t   Delphes PR #226 + our IDEA card at 3 T              (field only)
  s3_new_idea     Delphes PR #226 + upstream IDEA card (0f85523)
  s4_new_alfa     Delphes PR #226 + ALFA card (0f85523, 3 T)
Efficiency denominators: generated events (1000). Truth labels are read after candidate building
(diagnostic only). Resolutions use truth-matched candidates: half of the central 68% interval.
Photon: the candidate photon's reco energy and pseudorapidity against its linked MC particle
(reco_mc_energy, reco_mc_eta), required to be an MC photon.
"""
import argparse, json
import numpy as np, uproot, awkward as ak

N = 1000
MODES = {
    "lb": dict(p="lb", s0="outputs/studies/lbgamma_v5_calo_100k/stage1/signal_physics/chunk_0.root",
               root="outputs/studies/delphes_setups_lb/stage1", window=(5.0, 6.2),
               extra={"lb_lambda_mass": (1.10, 1.13)}),
    "mumu": dict(p="bs", s0="outputs/studies/bmumugamma_v5_calo_100k/stage1/bs2mumugamma/chunk_0.root",
                 root="outputs/studies/delphes_setups_mumu/stage1", window=(4.8, 6.0),
                 extra={"bs_dimuon_mass": (0.0, 5.5)}),
    # K*gamma and gamma gamma chains store no MC kinematics: efficiencies, candidates and mass widths only
    "kst": dict(p="bk", s0="outputs/studies/bkstgamma_v5_calo_100k/stage1/bd2kstgamma/chunk_0.root",
                root="outputs/studies/delphes_setups_kst/stage1", window=(4.6, 6.0), light=True,
                setups=["s0_original", "s3_new_idea", "s4_new_alfa"]),
    "gg": dict(p="gg", s0="outputs/studies/b2gammagamma_v5_calo_100k/stage1/bs2gammagamma/chunk_0.root",
               root="outputs/studies/delphes_setups_gg/stage1", window=(4.6, 6.2), light=True,
               setups=["s0_original", "s3_new_idea", "s4_new_alfa"]),
}
SETUPS = ["s0_original", "s1_new_ourcard", "s2_new_ourb3t", "s3_new_idea", "s4_new_alfa"]


def width(v):
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return None
    q = np.percentile(v, [16, 50, 84])
    return {"n": int(len(v)), "median": float(q[1]), "half68": float((q[2] - q[0]) / 2)}


def eff(k):
    return {"k": int(k), "eff": k / N, "err": float(np.sqrt(k * (N - k) / N) / N)}


def summarise_light(path, c):
    p = c["p"]
    t = uproot.open(path)["events"]
    photons = [f"{p}_photon_energy"] if p == "bk" else [f"{p}_photon1_energy", f"{p}_photon2_energy"]
    cols = ["event_entry", f"{p}_truth_matched", f"{p}_mass"] + photons + (["bk_kst_slot", "kst_mass"] if p == "bk" else [])
    a = t.arrays(cols)
    a = a[a.event_entry < N]
    tm = a[f"{p}_truth_matched"] == 1
    out = {"events_with_candidate": eff(ak.sum(ak.num(a[f"{p}_mass"]) > 0)),
           "events_with_truth_matched": eff(ak.sum(ak.any(tm, axis=1))),
           "candidates_per_event_with_candidate": float(ak.sum(ak.num(a[f"{p}_mass"])) / max(1, ak.sum(ak.num(a[f"{p}_mass"]) > 0)))}
    lo, hi = c["window"]
    v = ak.to_numpy(ak.flatten(a[f"{p}_mass"][tm]))
    out[f"{p}_mass_truth_matched"] = width(v[(v > lo) & (v < hi)])
    if p == "bk":
        km = ak.to_numpy(ak.flatten(a.kst_mass[a.bk_kst_slot][tm]))
        out["kst_mass_truth_matched"] = width(km[(km > 0.6) & (km < 1.2)])
    e = np.concatenate([ak.to_numpy(ak.flatten(a[x][tm])) for x in photons])
    out["photon_E_median_GeV"] = float(np.median(e)) if len(e) else None
    return out


def summarise(path, c):
    if c.get("light"):
        return summarise_light(path, c)
    p = c["p"]
    t = uproot.open(path)["events"]
    cols = ["event_entry", f"{p}_truth_matched", f"{p}_mass", f"{p}_photon_index", f"{p}_photon_px",
            f"{p}_photon_py", f"{p}_photon_pz", f"{p}_photon_energy",
            "reco_mc_pdg", "reco_mc_energy", "reco_mc_eta", "reco_p", "reco_mc_p"] + list(c["extra"])
    a = t.arrays(cols)
    a = a[a.event_entry < N]
    tm = a[f"{p}_truth_matched"] == 1
    out = {"events_with_candidate": eff(ak.sum(ak.num(a[f"{p}_mass"]) > 0)),
           "events_with_truth_matched": eff(ak.sum(ak.any(tm, axis=1))),
           "candidates_per_event_with_candidate": float(ak.sum(ak.num(a[f"{p}_mass"])) / max(1, ak.sum(ak.num(a[f"{p}_mass"]) > 0)))}
    lo, hi = c["window"]
    v = ak.to_numpy(ak.flatten(a[f"{p}_mass"][tm]))
    out[f"{p}_mass_truth_matched"] = width(v[(v > lo) & (v < hi)])
    for m, (lo, hi) in c["extra"].items():
        v = ak.to_numpy(ak.flatten(a[m][tm]))
        out[f"{m}_truth_matched"] = width(v[(v > lo) & (v < hi)])
    # signal photon of truth-matched candidates
    idx = a[f"{p}_photon_index"][tm]
    pdg = a.reco_mc_pdg[idx]
    is_g = pdg == 22
    e_rec = a[f"{p}_photon_energy"][tm][is_g]
    e_mc = a.reco_mc_energy[idx][is_g]
    px, py, pz = (a[f"{p}_photon_p{x}"][tm][is_g] for x in "xyz")
    eta_rec = np.arcsinh(ak.to_numpy(ak.flatten(pz)) / np.hypot(ak.to_numpy(ak.flatten(px)), ak.to_numpy(ak.flatten(py))))
    e_rec, e_mc = ak.to_numpy(ak.flatten(e_rec)), ak.to_numpy(ak.flatten(e_mc))
    eta_mc = ak.to_numpy(ak.flatten(a.reco_mc_eta[idx][is_g]))
    out["photon_dE_over_E"] = width((e_rec - e_mc) / e_mc)
    out["photon_deta_mrad"] = width((eta_rec - eta_mc) * 1e3)
    out["photon_E_median_GeV"] = float(np.median(e_mc)) if len(e_mc) else None
    rp, mp = ak.to_numpy(ak.flatten(a.reco_p)), ak.to_numpy(ak.flatten(a.reco_mc_p))
    ch = np.isin(np.abs(ak.to_numpy(ak.flatten(a.reco_mc_pdg))), [2212, 211, 13]) & (mp > 0)
    out["charged_dp_over_p"] = width((rp[ch] - mp[ch]) / mp[ch])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="outputs/studies/delphes_setups_lb/compare_setups.json")
    ap.add_argument("--modes", default="lb,mumu,kst,gg")
    args = ap.parse_args()
    res = {"note": __doc__.strip().splitlines()[0], "generated_events": N}
    for mode, c in MODES.items():
        if mode not in args.modes.split(","):
            continue
        r = {}
        for s in c.get("setups", SETUPS):
            path = c["s0"] if s == "s0_original" else f"{c['root']}/{s}/chunk_0.root"
            try:
                r[s] = {"input": path, **summarise(path, c)}
            except FileNotFoundError:
                r[s] = {"input": path, "missing": True}
        res[mode] = r
    with open(args.out, "w") as fh:
        json.dump(res, fh, indent=1)
    for mode, r in res.items():
        if not isinstance(r, dict) or mode == "note":
            continue
        print(f"== {mode}")
        rows = [k for k in next(v for v in r.values() if "missing" not in v) if k != "input"]
        for k in rows:
            vals = []
            for s in r:
                x = r[s].get(k) if "missing" not in r[s] else None
                if isinstance(x, dict) and "eff" in x:
                    vals.append(f"{x['eff']:.3f}±{x['err']:.3f}")
                elif isinstance(x, dict):
                    vals.append(f"{x['half68']:.4g}")
                elif x is None:
                    vals.append("-")
                else:
                    vals.append(f"{x:.4g}")
            print(f"  {k:34s} " + " | ".join(f"{v:>13s}" for v in vals))
        print("  columns: " + " | ".join(r))


if __name__ == "__main__":
    main()
