#!/usr/bin/env python3
"""Bs -> phi gamma signal cutflow per calorimeter design, from generated decays, with the Stage 1 functions and config.

Follows each generated decay through the steps of analysis/studies/bs2phigamma_reco.py using its own truth-matched tracks
and photon, so the last step equals the truth-matched candidates of Stage 1. Also: efficiency against the true decay time
for several cuts on the flight significance, which Stage 1 stores but does not cut on. Denominator: generated decays.

FCCAnalyses environment (source external/FCCAnalyses/setup.sh):
  python3 studies/phigamma/cutflow.py --input EDM4HEP_FILE --out OUT.json [--designs delphes cld ...]
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "analysis"), str(REPO / "analysis/studies")]
STEPS = ("generated decays", "primary vertex", "both kaon tracks", "photon above 2 GeV", "vertex fit",
         "vertex chi2", "phi mass window", "B mass 4.5-6.5 GeV", "same hemisphere")
FLIGHT_CUTS = (0., 1., 2., 3.)
TIME_BINS = (0., 0.5, 1., 2., 4., 20.)  # ps
CPP = r"""
namespace PhiCutflow {
using ROOT::VecOps::RVec;
std::vector<std::vector<double>> store(16);  // per decay: true time, last step passed, flight significance
int run(int slot, const RVec<edm4hep::ReconstructedParticleData>& reco, const RVec<edm4hep::TrackState>& tracks,
        const VertexingUtils::FCCAnalysesVertex& pv, const RVec<bool>& mask, const RVec<int>& photons, const RVec<float>& thrust,
        const RVec<int>& ar, const RVec<int>& am, const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& par,
        const FCCAnalyses::BKstGammaBuilder::Config& c, double mb) {
  using namespace FCCAnalyses::BDecayTime;
  namespace B = FCCAnalyses::BKstGammaBuilder;
  std::vector<int> nr(reco.size(), 0), nm(mc.size(), 0), of(mc.size(), -1);
  for (size_t j = 0; j < ar.size() && j < am.size(); ++j) { ++nr[ar[j]]; ++nm[am[j]]; of[am[j]] = ar[j]; }
  const auto matched = [&](int m) { return m >= 0 && nm[m] == 1 && nr[of[m]] == 1 ? of[m] : -1; };
  int n = 0;
  for (size_t res = 0; res < mc.size(); ++res) {
    const int b = std::abs(mc[res].PDG) == 333 ? parent(res, mc, par) : -1;
    if (b < 0 || std::abs(mc[b].PDG) != 531) continue;
    int plus = -1, minus = -1, gamma = -1;
    for (size_t m = 0; m < mc.size(); ++m) {
      if (mc[m].generatorStatus != 1) continue;
      const int p = parent(m, mc, par);
      if (p == (int)res && mc[m].PDG == 321) plus = m;
      if (p == (int)res && mc[m].PDG == -321) minus = m;
      if (p == b && mc[m].PDG == 22) gamma = m;
    }
    if (plus < 0 || minus < 0 || gamma < 0) continue;
    ++n;
    const TVector3 decay(mc[res].vertex.x, mc[res].vertex.y, mc[res].vertex.z);
    const double t = time_ps(decay - production(b, mc, par), {mc[b].momentum.x, mc[b].momentum.y, mc[b].momentum.z}, mb);
    int step = 0; double sig = -1.;
    const int rp = matched(plus), rm = matched(minus), rg = matched(gamma);
    const auto track = [&](int r) { return r >= 0 && reco[r].charge != 0 && reco[r].tracks_begin < tracks.size() && reco[r].tracks_begin < reco[r].tracks_end; };
    [&] {
      if (!B::inspect(reco, tracks, pv, photons).has_pv) return; step = 1;
      if (!track(rp) || !track(rm)) return; step = 2;
      if (rg < 0 || std::find(photons.begin(), photons.end(), rg) == photons.end()) return; step = 3;
      FCCAnalyses::BsMuMuGammaBuilder::Config f;
      f.vertex_max_chi2 = c.vertex_max_chi2; f.min_track_d0sig = c.min_track_d0sig;
      f.min_flight_xyz_mm = c.min_flight_xyz_mm; f.min_vertex_flight_xyz_sig = c.min_vertex_flight_xyz_sig;
      const auto fit = FCCAnalyses::BsMuMuGammaBuilder::fit_dimuon(reco, tracks, pv, mask, rp, rm, f);
      if (!fit.valid) return; step = 4; sig = fit.flight_xyz_sig;
      if (!fit.good) return; step = 5;
      const auto phi = B::add(B::with_mass(fit.plus_momentum, c.kaon_mass_gev), B::with_mass(fit.minus_momentum, c.pion_mass_gev));
      if (std::abs(B::mass(phi) - c.kst_mass_gev) >= c.kst_half_window_gev) return; step = 6;
      const B::FourMomentum g = {reco[rg].momentum.x, reco[rg].momentum.y, reco[rg].momentum.z, reco[rg].energy};
      const double m = B::mass(B::add(phi, g));
      if (m < c.b_mass_min_gev || m > c.b_mass_max_gev) return; step = 7;
      const float a = B::cos_to_thrust(phi, thrust), d = B::cos_to_thrust(g, thrust);
      if (c.require_same_hemisphere && !(a != -999.f && d != -999.f && a * d > 0.f)) return; step = 8;
    }();
    for (double x : {t, double(step), sig}) store[slot].push_back(x);
  }
  return n;
}
}
"""


def binomial(k, n):
    e = k / n if n else float("nan")
    return [e, float(np.sqrt(e * (1 - e) / n)) if n else float("nan")]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--events", type=int, default=1000)
    ap.add_argument("--designs", nargs="*", default=["delphes", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"])
    a = ap.parse_args()
    import ROOT
    from emulation import calo_container as calo, stage1
    import b_decay_time
    import bs2phigamma_reco as chain
    ROOT.gROOT.SetBatch(True)
    for lib in ("libFCCAnalyses", "libedm4hep"):
        ROOT.gSystem.Load(lib)
    ROOT.dummyLoader  # noqa: B018  loads the FCCAnalyses dictionary
    ROOT.gInterpreter.Declare("using namespace FCCAnalyses;")
    for h in ("bs_candidate_builder.h", "bkstgamma_candidate_builder.h", b_decay_time.HEADER):
        assert ROOT.gInterpreter.Declare(f'#include "{REPO / "analysis/studies" / h}"')
    for h in calo.HEADERS:
        assert ROOT.gInterpreter.Declare(f'#include "{calo.INCLUDE_DIR / h}"')
    assert ROOT.gInterpreter.Declare(CPP)
    df = calo.ensure_inputs(ROOT.RDataFrame("events", a.input).Range(a.events))
    df = (df.Define("PrimaryTracks", "VertexFitterSimple::get_PrimaryTracks(EFlowTrack_1, true, 4.5, 20e-3, 300, 0., 0., 0.)")
            .Define("PrimaryVertexObject", "VertexFitterSimple::VertexFitter_Tk(1, PrimaryTracks, true, 4.5, 20e-3, 300, 0., 0., 0., false)")
            .Define("PrimaryTrackMask", "VertexFitterSimple::IsPrimary_forTracks(EFlowTrack_1, PrimaryTracks)"))
    table, sums = calo.load_table(stage1.DEFAULT_TABLE), []
    for i, d in enumerate(a.designs):
        df, v = calo.attach(df, None if d == "delphes" else table[d])
        df = df.Define(f"thrust{i}", "Algorithms::calculate_thrust()(" + ", ".join(
            f"ReconstructedParticle::get_p{x}({v.particles})" for x in "xyz") + ")")
        df = df.Define(f"n{i}", f"PhiCutflow::run({i}, {v.particles}, EFlowTrack_1, PrimaryVertexObject, PrimaryTrackMask, "
                       f"{v.photons}, thrust{i}, {v.assoc_reco}, {v.assoc_mc}, Particle, MCParents, {chain.CPP_CONFIG}, {chain.B_MASS!r})")
        sums.append(df.Sum(f"n{i}"))
    events = int(df.Count().GetValue())
    out = {"input": a.input, "events": events, "config": str(chain.CONFIG_PATH.relative_to(REPO)), "steps": STEPS,
           "time_bins_ps": TIME_BINS, "flight_cuts": FLIGHT_CUTS, "designs": {}}
    for i, d in enumerate(a.designs):
        t, step, sig = np.array(ROOT.PhiCutflow.store[i], dtype=float).reshape(-1, 3).T
        passed = [int((step >= k).sum()) for k in range(len(STEPS))]
        r = out["designs"][d] = {"passed": passed, "cumulative": [p / passed[0] for p in passed],
                                 "conditional": [1.] + [q / p if p else None for p, q in zip(passed, passed[1:])]}
        final, bins = step == len(STEPS) - 1, np.digitize(t, TIME_BINS) - 1
        r["efficiency_vs_time"] = {f"{c:g}": [binomial(int((final & (sig >= c) & (bins == b)).sum()), int((bins == b).sum()))
                                              for b in range(len(TIME_BINS) - 1)] for c in FLIGHT_CUTS}
        r["efficiency_total"] = {f"{c:g}": binomial(int((final & (sig >= c)).sum()), len(t)) for c in FLIGHT_CUTS}
        print(f"{d:13s}", passed, {c: round(e[0], 3) for c, e in r["efficiency_total"].items()}, flush=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
