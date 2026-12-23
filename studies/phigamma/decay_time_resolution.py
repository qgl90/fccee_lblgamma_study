#!/usr/bin/env python3
"""B decay-time resolution for two-track radiative decays (Bs -> phi gamma, B0 -> K*0 gamma), per calorimeter design.

  t = m_B * (L . p) / |p|^2      L = two-track vertex - primary vertex, p = tracks + photon (reconstructed)

Tracks and photon are truth-matched (this measures resolution, not efficiency or background). Vertex and primary vertex
are the fits of the decay chains (bs_candidate_builder.h, VertexFitterSimple). The calorimeter enters through p only;
tracks and vertices are always those of the simulated tracker. Per design:
  sigma_t     half width of the central 68% of t_reco - t_true, split into the vertex part (true p) and momentum part (true L)
  dilution    mean of cos(dm * (t_reco - t_true)): the factor on the oscillation amplitude, no Gaussian assumption

Two decay-length estimates:
  vertex      two-track vertex projected on p, as above
  pointing    the B must fly from the primary vertex along p. Least squares for the length s in  V = PV + s u + noise,
              with covariance C = C_vertex + C_PV + (s sigma_u)^2: the tracks give an accurate line but a poor position
              along it, and u crosses that line at a large angle. sigma_u is the error on the B direction from the photon
              angle and energy, with the per-design resolutions of docs/data/calo_v4_review_20261223.json (K* gamma sample).
              `pull` is the half68 of (t_reco - t_true) / sigma; 1 means the error estimate is right.

Run in the FCCAnalyses environment (source external/FCCAnalyses/setup.sh):
  python3 studies/phigamma/decay_time_resolution.py --input FILE --mode phigamma|kstgamma --out OUT.json
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "analysis"))
MODES = {"phigamma": dict(b=531, res=333, d1=321, d2=321, dm=17.765, mass=5.36693),  # dm: ps^-1, HFLAV (radiative_flavour_reference.json)
         "kstgamma": dict(b=511, res=313, d1=321, d2=211, dm=0.5069, mass=5.27972)}
CPP = r"""
#include "TMatrixDSym.h"
namespace DecayTime {
using ROOT::VecOps::RVec;
using Reco = RVec<edm4hep::ReconstructedParticleData>;
using Mc = RVec<edm4hep::MCParticleData>;
std::vector<std::vector<double>> store(16);
constexpr double c_mm_per_ps = 0.299792458;
int parent(int i, const Mc& mc, const RVec<int>& par) {
  return i >= 0 && mc[i].parents_begin < mc[i].parents_end ? par[mc[i].parents_begin] : -1; }
int run(int slot, const Reco& reco, const RVec<edm4hep::TrackState>& tracks, const VertexingUtils::FCCAnalysesVertex& pv,
        const RVec<bool>& mask, const RVec<int>& ar, const RVec<int>& am, const Mc& mc, const RVec<int>& par,
        int pb, int pres, int pd1, int pd2, double mb, double sigma_angle, double sigma_energy) {
  auto& out = store[slot];
  int plus = -1, minus = -1, gamma = -1, b = -1, m_track = -1;
  const auto from_b = [&](int m, bool through_resonance) {
    int p = parent(m, mc, par);
    if (through_resonance) { if (p < 0 || std::abs(mc[p].PDG) != pres) return -1; p = parent(p, mc, par); }
    return p >= 0 && std::abs(mc[p].PDG) == pb ? p : -1; };
  for (size_t j = 0; j < ar.size() && j < am.size(); ++j) {
    const int r = ar[j], m = am[j], a = std::abs(mc[m].PDG);
    if (a == 22) { const int q = from_b(m, false); if (q >= 0 && reco[r].energy > 2. && (b < 0 || b == q)) { gamma = r; b = q; } }
    else if ((a == pd1 || a == pd2) && reco[r].charge != 0 && reco[r].tracks_end > reco[r].tracks_begin) {
      const int q = from_b(m, true);
      if (q >= 0 && (b < 0 || b == q)) { (reco[r].charge > 0 ? plus : minus) = r; m_track = m; b = q; }
    }
  }
  if (plus < 0 || minus < 0 || gamma < 0 || pv.ntracks < 2) return 0;
  FCCAnalyses::BsMuMuGammaBuilder::Config cfg;
  cfg.vertex_max_chi2 = 25.; cfg.min_track_d0sig = 0.; cfg.min_flight_xyz_mm = 0.; cfg.min_vertex_flight_xyz_sig = 0.;
  const auto fit = FCCAnalyses::BsMuMuGammaBuilder::fit_dimuon(reco, tracks, pv, mask, plus, minus, cfg);
  if (!fit.valid) return 0;
  int origin = b;  // follow Bs -> anti-Bs oscillation back to production
  for (int p = parent(origin, mc, par); p >= 0 && std::abs(mc[p].PDG) == pb; p = parent(p, mc, par)) origin = p;
  const TVector3 production(mc[origin].vertex.x, mc[origin].vertex.y, mc[origin].vertex.z);
  const int res = parent(m_track, mc, par);
  const TVector3 decay(mc[res].vertex.x, mc[res].vertex.y, mc[res].vertex.z);
  const TVector3 p_true(mc[b].momentum.x, mc[b].momentum.y, mc[b].momentum.z);
  const auto& g = reco[gamma];
  const TVector3 p_reco = fit.plus_momentum + fit.minus_momentum + TVector3(g.momentum.x, g.momentum.y, g.momentum.z);
  const TVector3 l_true = decay - production;
  const auto& v = pv.vertex.position;
  const TVector3 l_reco(fit.x - v.x, fit.y - v.y, fit.z - v.z);
  const auto t = [&](const TVector3& l, const TVector3& p) { return mb * l.Dot(p) / p.Mag2() / c_mm_per_ps; };
  const TVector3 u = p_true.Unit(), dv = TVector3(fit.x, fit.y, fit.z) - decay, dp = TVector3(v.x, v.y, v.z) - production;
  // pointing estimate
  RVec<edm4hep::TrackState> pair = {tracks[reco[plus].tracks_begin], tracks[reco[minus].tracks_begin]};
  const auto sc = VertexFitterSimple::VertexFitter_Tk(2, pair).vertex.covMatrix;
  const auto pc = pv.vertex.covMatrix;
  const TVector3 w = p_reco.Unit(), kk = fit.plus_momentum + fit.minus_momentum, pg = p_reco - kk;
  const double pb_reco = p_reco.Mag(), along = l_reco.Dot(w);
  const double su = std::hypot(sigma_angle * pg.Mag() / pb_reco,
                               sigma_energy * pg.Mag() * kk.Mag() * std::sin(kk.Angle(pg)) / (pb_reco * pb_reco));
  TMatrixDSym cov(3);
  const int at[3][3] = {{0, 1, 3}, {1, 2, 4}, {3, 4, 5}};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    cov(i, j) = sc[at[i][j]] + pc[at[i][j]] + (i == j ? along * along * su * su : 0.);
  double det = 0.;
  cov.Invert(&det);
  if (!(det > 0.)) return 0;
  double ud = 0., uu = 0.;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { ud += w[i] * cov(i, j) * l_reco[j]; uu += w[i] * cov(i, j) * w[j]; }
  const double unit = mb / pb_reco / c_mm_per_ps;
  const double t_point = ud / uu * unit, st = std::hypot(unit / std::sqrt(uu), t_point * sigma_energy * pg.Mag() / pb_reco);
  for (double x : {t_point, st, kk.Angle(p_reco),t(l_true, p_true), t(l_reco, p_reco), t(l_reco, p_true), t(l_true, p_reco), dv.Dot(u), dv.Cross(u).Mag(),
                   dp.Dot(u), p_true.Mag(), fit.plus_momentum.Angle(fit.minus_momentum)}) out.push_back(x);
  return 1;
}
}
"""


def half68(x):
    return float(np.subtract(*np.percentile(x, [84, 16])) / 2)


def summary(rows, dm, rng):
    point, sigma, phi_b_angle, true, reco, vertex, momentum, dl, dt, dpv, p, angle = rows.T
    d = reco - true
    q = point - true
    pick = rng.integers(0, len(d), (300, len(d)))
    return {"n": len(d), "sigma_t_fs": 1e3 * half68(d), "sigma_t_err_fs": 1e3 * float(np.std([half68(d[i]) for i in pick])),
            "median_shift_fs": 1e3 * float(np.median(d)), "rms_fs": 1e3 * float(np.std(d)),
            "sigma_vertex_part_fs": 1e3 * half68(vertex - true), "sigma_momentum_part_fs": 1e3 * half68(momentum - true),
            "dilution": float(np.mean(np.cos(dm * d))), "dilution_err": float(np.std(np.cos(dm * d)) / np.sqrt(len(d))),
            "vertex_longitudinal_um": 1e3 * half68(dl), "vertex_transverse_median_um": 1e3 * float(np.median(dt)),
            "pv_longitudinal_um": 1e3 * half68(dpv), "median_p_gev": float(np.median(p)),
            "pointing": {"sigma_t_fs": 1e3 * half68(q), "sigma_t_err_fs": 1e3 * float(np.std([half68(q[i]) for i in pick])),
                         "rms_fs": 1e3 * float(np.std(q)), "median_shift_fs": 1e3 * float(np.median(q)),
                         "dilution": float(np.mean(np.cos(dm * q))),
                         "dilution_err": float(np.std(np.cos(dm * q)) / np.sqrt(len(q))), "pull": half68(q / sigma),
                         "effective_dilution_per_event_errors": float(np.sqrt(np.mean(np.exp(-(dm * sigma) ** 2))))},
            "median_track_line_to_b_mrad": 1e3 * float(np.median(phi_b_angle)),
            "median_opening_mrad": 1e3 * float(np.median(angle))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True); ap.add_argument("--mode", choices=MODES, required=True)
    ap.add_argument("--events", type=int, default=1000); ap.add_argument("--out", required=True)
    ap.add_argument("--table", default="config/calo_designs_v4.json")
    ap.add_argument("--designs", nargs="*", default=["delphes", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"])
    a = ap.parse_args()
    import ROOT
    from emulation import calo_container as calo
    ROOT.gROOT.SetBatch(True)
    for lib in ("libFCCAnalyses", "libedm4hep"):
        ROOT.gSystem.Load(lib)
    ROOT.dummyLoader  # noqa: B018  loads the FCCAnalyses dictionary
    ROOT.gInterpreter.Declare("using namespace FCCAnalyses;")
    for header in (REPO / "analysis/studies/bs_candidate_builder.h", *(calo.INCLUDE_DIR / h for h in calo.HEADERS)):
        assert ROOT.gInterpreter.Declare(f'#include "{header}"')
    assert ROOT.gInterpreter.Declare(CPP)
    m = MODES[a.mode]
    df = calo.ensure_inputs(ROOT.RDataFrame("events", a.input).Range(a.events))
    df = (df.Define("PrimaryTracks", "VertexFitterSimple::get_PrimaryTracks(EFlowTrack_1, true, 4.5, 20e-3, 300, 0., 0., 0.)")
            .Define("PrimaryVertexObject", "VertexFitterSimple::VertexFitter_Tk(1, PrimaryTracks, true, 4.5, 20e-3, 300, 0., 0., 0., false)")
            .Define("PrimaryTrackMask", "VertexFitterSimple::IsPrimary_forTracks(EFlowTrack_1, PrimaryTracks)"))
    table, counts = calo.load_table(a.table), []
    review = json.loads((REPO / "docs/data/calo_v4_review_20261223.json").read_text())["samples"]["kst"]["designs"]
    names = a.designs
    for i, name in enumerate(names):
        df, v = calo.attach(df, None if name == "delphes" else table[name])
        res = review["delphes_input" if name == "delphes" else f"v4/{name}"]
        sigma_a, sigma_e = 1e-3 * res["angle_median_mrad"] / 1.177, 1e-2 * res["energy_half68_pct"]  # 2D median -> 1D sigma
        df = df.Define(f"n{i}", f"DecayTime::run({i}, {v.particles}, EFlowTrack_1, PrimaryVertexObject, PrimaryTrackMask, "
                       f"{v.assoc_reco}, {v.assoc_mc}, Particle, MCParents, {m['b']}, {m['res']}, {m['d1']}, {m['d2']}, {m['mass']}, {sigma_a!r}, {sigma_e!r})")
        counts.append(df.Sum(f"n{i}"))
    n_events = int(df.Count().GetValue())
    out = {"mode": a.mode, "input": a.input, "events": n_events, "dm_per_ps": m["dm"], "designs": {}}
    for i, name in enumerate(names):
        rows = np.array(ROOT.DecayTime.store[i], dtype=float).reshape(-1, 12)
        r = out["designs"][name] = summary(rows, m["dm"], np.random.default_rng(1))
        print(f"{name:13s} n={r['n']} sigma_t={r['sigma_t_fs']:.1f}+-{r['sigma_t_err_fs']:.1f} fs (vertex {r['sigma_vertex_part_fs']:.1f}, "
              f"momentum {r['sigma_momentum_part_fs']:.1f}) rms={r['rms_fs']:.0f} D={r['dilution']:.3f}+-{r['dilution_err']:.3f} | pointing "
              + "{sigma_t_fs:.1f}+-{sigma_t_err_fs:.1f} fs rms={rms_fs:.0f} shift={median_shift_fs:.1f} D={dilution:.3f}+-{dilution_err:.3f} "
                "pull={pull:.2f} Deff={effective_dilution_per_event_errors:.3f}".format(**r["pointing"]), flush=True)
    r = out["designs"][names[0]]
    print({k: round(v, 2) for k, v in r.items() if not isinstance(v, dict)})
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
