#!/usr/bin/env python3
"""B -> gamma gamma: pi0/eta veto, signal cost and Zbb rejection vs the veto-partner threshold.

Question (follow-up of gg_pi0_followups.py): lowering the partner threshold t raises the share of Zbb
fakes whose pi0/eta partner is reconstructed (23% at 2 GeV, 81% at 0.2 GeV). How much signal does a
pi0/eta veto lose to random soft photons at each t, and how much Zbb does the real veto remove?

Partners: every reconstructed neutral of type 22 in the input EDM4hep except the two candidate photons.
The Delphes Photon collection (used to build the candidates) stops at 2 GeV; type-22 neutrals go lower
and are MC photons (checked on bd2gammagamma chunk 0). Pair mass from the Delphes 4-momenta (massless).
Veto: candidate removed if m(candidate photon k, partner) is in the pi0 or eta window for k = 1 or 2,
with E(partner) > t. Windows: 5-95% quantiles of the true pi0 / eta pairs in Zbb (partner identified as
the reco particle of the MC sibling, via its reco energy sib_reco_e from gg_pi0_records.py).

Samples (BDT > 0.4 with the gg model, idea_delphes emulated mass 4.9-5.7 GeV, test split):
  signal  sig_v5_mva_gg bd2gammagamma, bs2gammagamma, gg_truth_matched == 1
  Zbb     the gg_pi0_records.py cut0p4 records (slice test split + soft-cut files)
Truth/entry readback after selection only (entry_map for the central entry). Delphes IDEA photons only:
the partner energies and pair masses are not emulated per calorimeter design (limitation).

Usage:
  myenv/run python studies/mva/gg_pi0_veto.py collect --model-dir <gg model> --records <dir>/cut0p4_s*.parquet \
      --out <dir>/veto_cands.parquet --workers 20
  myenv/run python studies/mva/gg_pi0_veto.py analyze --cands <dir>/veto_cands.parquet \
      --records <dir>/cut0p4_s*.parquet --out docs/data/gg_pi0_veto_cost_20261206.json --fig studies/mva/figures/gg_pi0_veto_cost.png
"""
import argparse
import collections
import glob
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
REPO = Path(__file__).resolve().parents[2]
XRD = "root://eoslhcb.cern.ch/"
EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies"
R = "ReconstructedParticles/ReconstructedParticles."
THRESHOLDS = [0.1, 0.2, 0.3, 0.5, 1.0, 2.0]
WINDOW = (4.9, 5.7)
SIGNALS = ["bd2gammagamma", "bs2gammagamma"]
PMIN = 0.05  # partners stored above this energy [GeV]


def partners(ev, i1, i2):
    """Per candidate photon: (E_partner, m_pair) for all type-22 neutrals except the candidate photons."""
    e, px, py, pz, ty, ch = ev
    out = []
    for k in (i1, i2):
        es, ms = [], []
        for j in range(len(e)):
            if j in (i1, i2) or ty[j] != 22 or ch[j] != 0 or e[j] < PMIN:
                continue
            dot = px[k] * px[j] + py[k] * py[j] + pz[k] * pz[j]
            m2 = 2.0 * (e[k] * e[j] - dot)
            es.append(float(e[j])); ms.append(float(np.sqrt(max(m2, 0.0))))
        out.append((es, ms))
    return out


def read_event(tree, j):
    a = tree.arrays([R + x for x in ("energy", "momentum.x", "momentum.y", "momentum.z", "type", "charge")],
                    entry_start=j, entry_stop=j + 1, how=tuple)
    return [np.asarray(x[0]) for x in a]


def job_signal(arg):
    import awkward as ak
    import uproot
    import xgboost as xgb
    import entry_map
    import train_mode_bdt as tm
    sample, stage1, central, model_dir = arg
    summ = json.loads((Path(model_dir) / "training_summary.json").read_text())
    feats = summ["features"]; bst = xgb.Booster(); bst.load_model(str(Path(model_dir) / "model.json"))
    t = uproot.open(XRD + stage1)["events"]
    if t.num_entries == 0:
        return [], {}
    cols = ["event_entry", "gg_photon1_index", "gg_photon2_index", "gg_photon1_energy", "reco_mc_index",
            "gg_truth_matched", "gg_mass_calo_idea_delphes"]
    arr = t.arrays(list(dict.fromkeys(cols + feats)))
    n = ak.to_numpy(ak.num(arr.gg_photon1_index))
    X = np.column_stack([ak.to_numpy(ak.flatten(arr[c])).astype(np.float32) for c in feats])
    X[~np.isfinite(X)] = -999.0
    score = ak.unflatten(bst.predict(xgb.DMatrix(X)), n)
    test = tm.split_code([sample] * len(arr), [Path(stage1).name] * len(arr), ak.to_numpy(arr.event_entry)) == 2
    md = arr.gg_mass_calo_idea_delphes
    base = (score > 0.4) & (arr.gg_truth_matched == 1) & (md > WINDOW[0]) & (md < WINDOW[1]) & test[:, None]
    rows = np.flatnonzero(ak.to_numpy(ak.any(base, axis=1)))
    out = []
    if not len(rows):
        return out, {}
    ct = uproot.open(central)["events"]
    ci = entry_map.CentralIndex(ct)
    for r in rows:
        cs = np.flatnonzero(ak.to_numpy(base[r]))
        i1 = int(arr.gg_photon1_index[r][cs[0]])
        j = ci.find(len(arr.reco_mc_index[r]), i1, arr.gg_photon1_energy[r][cs[0]], arr.reco_mc_index[r][i1])
        if j < 0:
            continue
        ev = read_event(ct, j)
        for c in cs:
            a1, a2 = int(arr.gg_photon1_index[r][c]), int(arr.gg_photon2_index[r][c])
            (e1, m1), (e2, m2) = partners(ev, a1, a2)
            out.append({"role": "signal", "sample": sample, "file": Path(stage1).name, "event_entry": int(arr.event_entry[r]),
                        "central_entry": j, "candidate_slot": int(c), "score": float(score[r][c]),
                        "mass": float(md[r][c]), "g1_e": float(ev[0][a1]), "g2_e": float(ev[0][a2]),
                        "p1_e": e1, "p1_m": m1, "p2_e": e2, "p2_m": m2})
    return out, dict(ci.stats)


def job_zbb(arg):
    import awkward as ak
    import uproot
    stage1, central, recs = arg
    t = uproot.open(XRD + stage1)["events"]
    arr = t.arrays(["event_entry", "gg_photon1_index", "gg_photon2_index"])
    pos = {int(e): i for i, e in enumerate(ak.to_numpy(arr.event_entry))}
    ct = uproot.open(central)["events"]
    out, cache = [], {}
    for rec in recs:
        r = pos[rec["event_entry"]]; c = rec["candidate_slot"]; j = rec["central_entry"]
        if j not in cache:
            cache = {j: read_event(ct, j)}
        ev = cache[j]
        a1, a2 = int(arr.gg_photon1_index[r][c]), int(arr.gg_photon2_index[r][c])
        (e1, m1), (e2, m2) = partners(ev, a1, a2)
        out.append({"role": "zbb", "sample": rec["study"], "file": rec["file"], "event_entry": rec["event_entry"],
                    "central_entry": j, "candidate_slot": c, "score": rec["score"], "mass": rec["mass_idea_delphes"],
                    "g1_e": float(ev[0][a1]), "g2_e": float(ev[0][a2]), "p1_e": e1, "p1_m": m1, "p2_e": e2, "p2_m": m2})
    return out, {}


def zbb_records(paths):
    d = pd.concat([pd.read_parquet(p) for p in paths], ignore_index=True)
    return d[(d.score > 0.4) & (d.mass_idea_delphes > WINDOW[0]) & (d.mass_idea_delphes < WINDOW[1])].reset_index(drop=True)


def staged_map(study):
    m = {}
    for sf in glob.glob(str(REPO / f"work/condor_tasks/{study}/stage1/status/*.json")):
        st = json.load(open(sf))
        if st.get("state") == "done":
            m[Path(st["staged"][0]).name if study.startswith("zbb") else (Path(sf).stem.rsplit("_chunk", 1)[0], st["staged"][0])] = \
                (st["staged"][0], st["command"].split()[-1])
    return m


def collect(a):
    jobs_s, jobs_z = [], []
    sig = staged_map("sig_v5_mva_gg")
    for (sample, stage1), (_, central) in sorted(sig.items()):
        if sample in SIGNALS:
            jobs_s.append((sample, stage1, central, str(a.model_dir)))
    recs = zbb_records(a.records)
    for (study, f), g in recs.groupby(["study", "file"]):
        stage1, central = staged_map_cache(study)[f]
        jobs_z.append((stage1, central, g.sort_values("central_entry").to_dict("records")))
    if a.max_files:
        jobs_s, jobs_z = jobs_s[:a.max_files], jobs_z[:a.max_files]
    print(f"signal files {len(jobs_s)}, zbb files {len(jobs_z)} ({len(recs)} candidates)", flush=True)
    rows, emap = [], collections.Counter()
    with ProcessPoolExecutor(a.workers) as ex:
        for i, (o, s) in enumerate(ex.map(job_signal, jobs_s)):
            rows += o; emap.update(s)
        print(f"signal candidates {len(rows)}, entry_map {dict(emap)}", flush=True)
        for i, (o, _) in enumerate(ex.map(job_zbb, jobs_z, chunksize=8)):
            rows += o
            if i % 500 == 0:
                print(f"zbb file {i}/{len(jobs_z)}, rows {len(rows)}", flush=True)
    df = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(a.out)
    Path(a.out + ".meta.json").write_text(json.dumps({"model_dir": str(a.model_dir), "records": a.records,
                                                      "signal_entry_map": dict(emap), "partner_min_gev": PMIN,
                                                      "window_gev": WINDOW, "cut": 0.4}, indent=1) + "\n")
    print("wrote", a.out, df.role.value_counts().to_dict())


_SM = {}


def staged_map_cache(study):
    if study not in _SM:
        _SM[study] = staged_map(study)
    return _SM[study]


def vetoed(df, t, wins):
    out = np.zeros(len(df), bool)
    for k in (1, 2):
        for i, (es, ms) in enumerate(zip(df[f"p{k}_e"], df[f"p{k}_m"])):
            if out[i]:
                continue
            es, ms = np.asarray(es), np.asarray(ms)
            sel = es > t
            for lo, hi in wins:
                if np.any(sel & (ms > lo) & (ms < hi)):
                    out[i] = True
                    break
    return out


def analyze(a):
    df = pd.read_parquet(a.cands)
    recs = zbb_records(a.records)
    z = df[df.role == "zbb"].merge(recs[["study", "file", "event_entry", "candidate_slot", "p1_parent", "p2_parent",
                                         "p1_sib_reco", "p2_sib_reco", "p1_sib_reco_e", "p2_sib_reco_e", "p1_sib_e", "p2_sib_e"]],
                                   left_on=["sample", "file", "event_entry", "candidate_slot"],
                                   right_on=["study", "file", "event_entry", "candidate_slot"], how="left")
    # true-pair masses: the partner whose reco energy equals the sibling's reco energy
    true_m = {111: [], 221: []}
    true_pairs = []
    for k in (1, 2):
        for es, ms, par, sr, se in zip(z[f"p{k}_e"], z[f"p{k}_m"], z[f"p{k}_parent"], z[f"p{k}_sib_reco"], z[f"p{k}_sib_reco_e"]):
            if sr != 2 or par not in (111, 221):
                continue
            hit = np.flatnonzero(np.asarray(es, np.float32) == np.float32(se))
            if len(hit):
                true_m[int(par)].append(ms[hit[0]]); true_pairs.append((int(par), es[hit[0]], ms[hit[0]]))
    wins = {p: tuple(float(x) for x in np.quantile(true_m[p], [0.05, 0.95])) for p in (111, 221)}
    res = {"inputs": {"cands": a.cands, "meta": json.loads(Path(a.cands + ".meta.json").read_text()),
                      "n_signal": {s: int((df["sample"] == s).sum()) for s in SIGNALS}, "n_zbb": int(len(z))},
           "selection": "gg BDT > 0.4, idea_delphes emulated mass 4.9-5.7 GeV, test split; signal truth-matched",
           "partners": "type-22 reco neutrals except the candidate photons, Delphes IDEA 4-momenta",
           "windows_gev": {"pi0": wins[111], "eta": wins[221]},
           "true_pairs": {"pi0": len(true_m[111]), "eta": len(true_m[221]),
                          "pi0_median_mass": float(np.median(true_m[111])), "eta_median_mass": float(np.median(true_m[221]))},
           "scan": {}}
    sig = {s: df[df["sample"] == s] for s in SIGNALS}
    for t in THRESHOLDS:
        row = {}
        for lab, w in (("pi0", [wins[111]]), ("pi0+eta", [wins[111], wins[221]])):
            r = {f"signal_vetoed_{s}": float(vetoed(d, t, w).mean()) for s, d in sig.items()}
            vz = vetoed(z, t, w)
            r["zbb_vetoed"] = float(vz.mean())
            r["zbb_vetoed_n"] = int(vz.sum())
            # "resolved" upper bound at t from the records' own truth (partner reconstructed above t)
            res_ub = np.zeros(len(z), bool)
            for k in (1, 2):
                res_ub |= z[f"p{k}_parent"].isin((111, 221)).to_numpy() & (z[f"p{k}_sib_reco"] == 2).to_numpy() & \
                          (z[f"p{k}_sib_e"] >= t).to_numpy()
            r["zbb_true_partner_reco_above_t"] = float(res_ub.mean())
            r["zbb_vetoed_without_true_partner"] = float((vz & ~res_ub).mean())
            row[lab] = r
        res["scan"][str(t)] = row
    # separate pi0 and eta partner thresholds; figure of merit eps_s/sqrt(eps_b) (background-dominated limit)
    res["combined"] = []
    vs = {t: {s: vetoed(d, t, [wins[111]]) for s, d in sig.items()} for t in THRESHOLDS}
    vz = {t: vetoed(z, t, [wins[111]]) for t in THRESHOLDS}
    es_ = {t: {s: vetoed(d, t, [wins[221]]) for s, d in sig.items()} for t in THRESHOLDS}
    ez = {t: vetoed(z, t, [wins[221]]) for t in THRESHOLDS}
    for tp in (0.1, 0.2, 0.3, 0.5, 1.0):
        for te in (None, 0.5, 1.0, 2.0):
            kz = 1 - (vz[tp] | (ez[te] if te else False)).mean()
            ks = {s: 1 - (vs[tp][s] | (es_[te][s] if te else False)).mean() for s in sig}
            ksm = float(np.mean(list(ks.values())))
            res["combined"].append({"pi0_t": tp, "eta_t": te, "signal_kept": {s: float(v) for s, v in ks.items()},
                                    "zbb_kept": float(kz), "fom_mean_signal": ksm / float(np.sqrt(kz))})
    res["notes"] = ("Signal loss is random-coincidence loss (signal photons are direct). Zbb 'vetoed_without_true_partner' "
                    "is the same random coincidence on background. Not emulated per design: pair masses and partner "
                    "energies are Delphes IDEA. Window from the 5-95% quantiles of true pairs (all partner energies > 0.05 GeV).")
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: res[k] for k in ("inputs", "windows_gev", "true_pairs")}, indent=1, default=str)[:3000])
    for t, row in res["scan"].items():
        for lab, r in row.items():
            print(f"t={t:>4} {lab:8s} " + " ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    if a.fig:
        plot(res, true_pairs, a.fig)


def plot(res, true_pairs, fig_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    ts = [float(t) for t in res["scan"]]
    for lab, ls, mk in (("pi0", "-", "o"), ("pi0+eta", "--", "s")):
        sc = [res["scan"][t][lab] for t in res["scan"]]
        nm = "π0 veto" if lab == "pi0" else "π0 + η veto"
        axs[0].plot(ts, [100 * r["zbb_vetoed"] for r in sc], ls, marker=mk, color="#257de0", lw=2, ms=6,
                    label=f"Z→bb fakes removed, {nm}")
        for s_, col in (("bd2gammagamma", "#f47230"), ("bs2gammagamma", "#00b894")):
            axs[0].plot(ts, [100 * r[f"signal_vetoed_{s_}"] for r in sc], ls, marker=mk, color=col, lw=2, ms=6,
                        label=f"signal lost, {'B0' if s_.startswith('bd') else 'Bs'}→γγ, {nm}")
    ub = [res["scan"][t]["pi0"]["zbb_true_partner_reco_above_t"] for t in res["scan"]]
    axs[0].plot(ts, [100 * x for x in ub], ":", color="#555555", lw=1.5, label="Z→bb: true partner reco above t (bound)")
    axs[0].set_xscale("log"); axs[0].set_xlabel("veto-partner threshold t [GeV]"); axs[0].set_ylabel("candidates vetoed [%]")
    axs[0].set_title("BDT > 0.4, Delphes IDEA photons, common partner threshold", fontsize=11)
    axs[0].legend(fontsize=7, frameon=False, loc="upper right"); axs[0].grid(alpha=0.25)
    tp = np.array(true_pairs, dtype=float)
    bins = np.linspace(0, 0.8, 81)
    for p, col, nm in ((111, "#257de0", "true π0 pairs"), (221, "#f47230", "true η pairs")):
        axs[1].hist(tp[tp[:, 0] == p, 2], bins=bins, histtype="step", lw=2, color=col, label=nm)
    for key, col in (("pi0", "#257de0"), ("eta", "#f47230")):
        for x in res["windows_gev"][key]:
            axs[1].axvline(x, color=col, ls=":", lw=1.2)
    axs[1].set_xlabel("m(candidate photon, partner) [GeV]"); axs[1].set_ylabel("Z→bb candidate photons")
    axs[1].set_title("veto windows (5–95% of true pairs, dotted)", fontsize=11)
    axs[1].legend(fontsize=8, frameon=False)
    for ax in axs:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(fig_path, dpi=130)
    print("wrote", fig_path)


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("collect")
    c.add_argument("--model-dir", type=Path, required=True)
    c.add_argument("--records", nargs="+", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--workers", type=int, default=16)
    c.add_argument("--max-files", type=int, default=0, help="smoke test: first N files of each kind")
    n = sp.add_parser("analyze")
    n.add_argument("--cands", required=True)
    n.add_argument("--records", nargs="+", required=True)
    n.add_argument("--out", required=True)
    n.add_argument("--fig")
    a = ap.parse_args()
    collect(a) if a.cmd == "collect" else analyze(a)


if __name__ == "__main__":
    main()
