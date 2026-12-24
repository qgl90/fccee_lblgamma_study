"""Photon response of two design tables and of the Delphes input on the same <= 1000 events of one sample.

    compare_tables.py --input FILE --sample NAME --out OUT.json [--tables v3.json v4.json]

Run in the FCCAnalyses environment. Per sample and design it records
  photons   selected photons, and for photons above 2 GeV the response to their MC photons: energy residual,
            angle to the true flight direction (median), for all and for displaced photons (origin > 1 mm in r)
  mass      half width of the central 68% of m(true rest of the b hadron + measured signal photon(s)): only the
            calorimeter enters, tracks are true. Signal photon = MC photon whose parent is a b hadron.
Both tables use the event-content seed, so a design has the same random numbers in both and their difference is not
diluted by statistical noise. Uncertainty: bootstrap over events.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import ROOT

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "analysis"))
from emulation import calo_container as calo  # noqa: E402

ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gInterpreter.AddIncludePath(str(calo.INCLUDE_DIR))
CODE = r"""
#include <set>
#include "TLorentzVector.h"
#include "TVector3.h"
#include "calo_container.h"
namespace R {
using Mc = ROOT::VecOps::RVec<edm4hep::MCParticleData>;
using Reco = ROOT::VecOps::RVec<edm4hep::ReconstructedParticleData>;
using Ints = ROOT::VecOps::RVec<int>;
struct Out { ROOT::VecOps::RVec<double> de, angle, rxy, mass; };
using Packed = ROOT::VecOps::RVec<double>;  // n_selected, n_response, (de, angle, rxy) x n_response, masses
bool is_b(int pdg) { const int a = std::abs(pdg); return (a / 100) % 10 == 5 || (a / 1000) % 10 == 5; }
Out response(const Reco& reco, const Ints& selected, const Ints& ar, const Ints& am, const Mc& mc, const Ints& parents) {
  Out out;
  std::map<int, int> cluster_of;                 // MC photon -> selected reco photon
  std::map<int, std::vector<int>> members;
  std::vector<char> sel(reco.size(), 0);
  for (int r : selected) sel[r] = 1;
  for (size_t j = 0; j < ar.size(); ++j) {
    const int r = ar[j], m = am[j];
    if (r < 0 || m < 0 || !sel[r] || mc[m].PDG != 22 || mc[m].generatorStatus != 1) continue;
    members[r].push_back(m); cluster_of[m] = r;
  }
  for (const auto& [r, ms] : members) {
    TVector3 t; double e = 0, rxy = 0, lead = 0;
    for (int m : ms) {
      const auto& p = mc[m]; const TVector3 v(p.momentum.x, p.momentum.y, p.momentum.z);
      t += v; e += v.Mag();
      if (v.Mag() > lead) { lead = v.Mag(); rxy = std::hypot(double(p.vertex.x), double(p.vertex.y)); }
    }
    const TVector3 q(reco[r].momentum.x, reco[r].momentum.y, reco[r].momentum.z);
    if (e < 2.) continue;
    out.de.push_back(reco[r].energy / e - 1.); out.angle.push_back(1e3 * q.Angle(t)); out.rxy.push_back(rxy);
  }
  std::map<int, std::vector<int>> signal;        // b hadron -> its photons
  for (size_t m = 0; m < mc.size(); ++m) {
    if (mc[m].PDG != 22 || mc[m].generatorStatus != 1) continue;
    for (unsigned k = mc[m].parents_begin; k < mc[m].parents_end; ++k)
      if (is_b(mc[parents[k]].PDG) && mc[m].momentum.x * mc[m].momentum.x + mc[m].momentum.y * mc[m].momentum.y +
          mc[m].momentum.z * mc[m].momentum.z > 4.) signal[parents[k]].push_back(m);
  }
  for (const auto& [b, gs] : signal) {
    const auto lv = [&](int i) { TLorentzVector v; v.SetXYZM(mc[i].momentum.x, mc[i].momentum.y, mc[i].momentum.z, mc[i].mass); return v; };
    TLorentzVector sum = lv(b); bool ok = true; std::set<int> used;
    for (int g : gs) sum -= lv(g);
    for (int g : gs) {
      const auto it = cluster_of.find(g);
      if (it == cluster_of.end() || !used.insert(it->second).second) { ok = false; break; }
      const auto& q = reco[it->second];
      sum += TLorentzVector(q.momentum.x, q.momentum.y, q.momentum.z, q.energy);
    }
    if (ok) out.mass.push_back(sum.M() - mc[b].mass);
  }
  return out;
}
Packed pack(const Reco& reco, const Ints& selected, const Ints& ar, const Ints& am, const Mc& mc, const Ints& parents) {
  const Out o = response(reco, selected, ar, am, mc, parents);
  Packed p{double(selected.size()), double(o.de.size())};
  for (const auto* v : {&o.de, &o.angle, &o.rxy, &o.mass}) p.insert(p.end(), v->begin(), v->end());
  return p;
}
// Results go to one flat buffer per design: converting per-event arrays to Python exhausts cling's memory.
std::vector<std::vector<double>> store(64);
int keep(int design, const Packed& p) {
  store[design].push_back(p.size());
  store[design].insert(store[design].end(), p.begin(), p.end());
  return 1;
}
Packed pack(const FCCAnalyses::CaloContainer::Event& e, const Mc& mc, const Ints& parents) {
  return pack(e.particles, e.selected_photons, e.assoc_reco, e.assoc_mc, mc, parents);
}
}
"""


def half68(x):
    lo, hi = np.percentile(x, [16, 84])
    return 0.5 * (hi - lo)


def summary(ev, rng):
    de, angle, rxy, mass = (np.concatenate([np.asarray(v, float) for v in ev[k]]) for k in ("de", "angle", "rxy", "mass"))
    out = {"n_selected": int(np.sum(np.concatenate(ev["n"]))), "energy_half68_pct": 100 * half68(de),
           "angle_median_mrad": float(np.median(angle)), "n_displaced": int((rxy > 1).sum())}
    if (rxy > 1).sum() > 20:
        out["angle_median_displaced_mrad"] = float(np.median(angle[rxy > 1]))
    if len(mass) > 100:
        boot = [half68(rng.choice(mass, len(mass))) for _ in range(200)]
        out.update(n_mass=len(mass), mass_half68_mev=1e3 * half68(mass), mass_half68_err_mev=1e3 * float(np.std(boot)),
                   mass_median_shift_mev=1e3 * float(np.median(mass)))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--events", type=int, default=1000)
    ap.add_argument("--tables", nargs="+", default=["config/calo_designs_v3.json", "config/calo_designs_v4.json"])
    a = ap.parse_args()
    if not 0 < a.events <= 1000:
        ap.error("at most 1000 events")
    assert ROOT.gInterpreter.Declare(CODE)
    df = calo.ensure_inputs(ROOT.RDataFrame("events", a.input).Range(a.events))
    n = calo.NOMINAL
    expressions = {"delphes_input": f"R::pack({n.particles}, {n.photons}, {n.assoc_reco}, {n.assoc_mc}, "
                                    "Particle, MCParents)"}
    for table in a.tables:
        tag = Path(table).stem.rsplit("_", 1)[1]
        for name, design in calo.load_table(table).items():
            event = calo.event_expression({**design, "seed": "content"})
            expressions[f"{tag}/{name}"] = f"R::pack({event}, Particle, MCParents)"
    counts = []
    for i, expression in enumerate(expressions.values()):  # one column per design keeps the JIT small
        df = df.Define(f"r{i}", f"R::keep({i}, {expression})")
        counts.append(df.Sum(f"r{i}"))
    n_events = int(counts[0].GetValue())

    def unpack(design):
        flat = np.array(ROOT.R.store[design], dtype=float)
        column, at = [], 0
        while at < len(flat):
            column.append(flat[at + 1:at + 1 + int(flat[at])])
            at += 1 + int(flat[at])
        assert len(column) == n_events
        out = {k: [] for k in ("n", "de", "angle", "rxy", "mass")}
        for row in column:
            m = int(row[1])
            for k, v in zip(out, (row[:1], *(row[2 + j * m:2 + (j + 1) * m] for j in range(3)), row[2 + 3 * m:])):
                out[k].append(v)
        return out
    rng = np.random.default_rng(1)
    result = {"sample": a.sample, "input": a.input, "events": n_events, "designs": {
        name: summary(unpack(i), rng) for i, name in enumerate(expressions)}}
    Path(a.out).write_text(json.dumps(result, indent=1) + "\n")
    print(a.sample, "ok", result["events"])
