// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Decay time of a B -> (two tracks) gamma candidate, t = m_B (L . p) / |p|^2, in ps, by two methods:
//   vertex     L = two-track vertex - primary vertex, projected on the reconstructed momentum p
//   direction  the B must fly from the primary vertex along p: least squares for the length s in
//              V = PV + s u + noise, covariance C_vertex + C_PV + (s sigma_u)^2. The two tracks give an accurate
//              line but a poor position along it; u crosses that line at a large angle.
// sigma_u, the error on the B direction, comes from the photon angle and energy resolutions of the calorimeter
// design (one number each, analysis/studies/b_decay_time.py). true_time is truth only: attach it after building.
#ifndef RADIATIVE_B_DECAY_TIME_H
#define RADIATIVE_B_DECAY_TIME_H

#include <cmath>
#include <cstdlib>
#include <vector>

#include "ROOT/RVec.hxx"
#include "TMatrixDSym.h"
#include "TVector3.h"
#include "edm4hep/MCParticleData.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "edm4hep/TrackState.h"

namespace FCCAnalyses::BDecayTime {

using ROOT::VecOps::RVec;
constexpr double c_mm_per_ps = 0.299792458;

inline double time_ps(const TVector3& flight_mm, const TVector3& p, double mass) {
  return mass * flight_mm.Dot(p) / p.Mag2() / c_mm_per_ps;
}

struct Estimate {
  bool valid = false;
  double t_direction = -999., t_direction_err = -999., t_vertex = -999.;
};

// `fit` is the VertexFitterSimple two-track fit, `photon` the reconstructed photon momentum.
inline Estimate estimate(const VertexingUtils::FCCAnalysesVertex& fit, const VertexingUtils::FCCAnalysesVertex& pv,
                         const TVector3& photon, double mass, double sigma_angle, double sigma_energy) {
  Estimate out;
  const auto& tracks = fit.updated_track_momentum_at_vertex;
  if (fit.ntracks != 2 || tracks.size() != 2 || pv.ntracks < 2) return out;
  const auto &v = fit.vertex.position, &o = pv.vertex.position;
  const TVector3 l(v.x - o.x, v.y - o.y, v.z - o.z), pair = tracks[0] + tracks[1], p = pair + photon, w = p.Unit();
  const double mag = p.Mag(), along = l.Dot(w);
  const double su = std::hypot(sigma_angle * photon.Mag() / mag,
                               sigma_energy * photon.Mag() * pair.Mag() * std::sin(pair.Angle(photon)) / (mag * mag));
  const auto &sc = fit.vertex.covMatrix, &pc = pv.vertex.covMatrix;
  static constexpr int at[3][3] = {{0, 1, 3}, {1, 2, 4}, {3, 4, 5}};
  TMatrixDSym cov(3);
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    cov(i, j) = sc[at[i][j]] + pc[at[i][j]] + (i == j ? along * along * su * su : 0.);
  double det = cov.Determinant();
  if (!(std::isfinite(det) && det > 0.)) return out;
  cov.Invert(&det);
  double ud = 0., uu = 0.;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { ud += w[i] * cov(i, j) * l[j]; uu += w[i] * cov(i, j) * w[j]; }
  if (!(uu > 0.)) return out;
  const double unit = mass / mag / c_mm_per_ps;
  out.t_vertex = time_ps(l, p, mass);
  out.t_direction = ud / uu * unit;
  out.t_direction_err = std::hypot(unit / std::sqrt(uu), out.t_direction * sigma_energy * photon.Mag() / mag);
  out.valid = std::isfinite(out.t_direction) && std::isfinite(out.t_direction_err) && std::isfinite(out.t_vertex);
  return out;
}

struct Result {
  std::vector<int> valid;
  std::vector<float> t_direction, t_direction_err, t_vertex;
};

// One entry per candidate (not named "candidates": RDataFrame would substitute the column of that name), given the reco indices of its two tracks and its photon.
inline Result compute(const RVec<edm4hep::ReconstructedParticleData>& particles, const RVec<edm4hep::TrackState>& tracks,
                         const VertexingUtils::FCCAnalysesVertex& pv, const std::vector<int>& plus,
                         const std::vector<int>& minus, const std::vector<int>& photon, double mass, double sigma_angle,
                         double sigma_energy) {
  Result out;
  for (size_t i = 0; i < photon.size(); ++i) {
    RVec<edm4hep::TrackState> pair = {tracks[particles[plus[i]].tracks_begin], tracks[particles[minus[i]].tracks_begin]};
    const auto& g = particles[photon[i]].momentum;
    const auto e = estimate(VertexFitterSimple::VertexFitter_Tk(2, pair), pv, TVector3(g.x, g.y, g.z), mass, sigma_angle,
                            sigma_energy);
    out.valid.push_back(e.valid);
    out.t_direction.push_back(e.valid ? e.t_direction : -999.);
    out.t_direction_err.push_back(e.valid ? e.t_direction_err : -999.);
    out.t_vertex.push_back(e.valid ? e.t_vertex : -999.);
  }
  return out;
}

inline int parent(int i, const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& parents) {
  return i >= 0 && mc[i].parents_begin < mc[i].parents_end ? parents[mc[i].parents_begin] : -1;
}

// Production vertex of a B meson, following B -> anti-B oscillation entries back to the first one.
inline TVector3 production(int b, const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& parents) {
  int origin = b;
  for (int p = parent(b, mc, parents); p >= 0 && std::abs(mc[p].PDG) == std::abs(mc[b].PDG); p = parent(p, mc, parents))
    origin = p;
  return {mc[origin].vertex.x, mc[origin].vertex.y, mc[origin].vertex.z};
}

// True decay time per candidate; -999 unless b_index is set. The B decay point is the production point of the
// resonance, the parent of the candidate's first track.
inline std::vector<float> true_time(const std::vector<int>& b_index, const std::vector<int>& first_track,
                                    const std::vector<int>& reco_mc_index, const RVec<edm4hep::MCParticleData>& mc,
                                    const RVec<int>& parents, double mass) {
  std::vector<float> out;
  for (size_t i = 0; i < b_index.size(); ++i) {
    const int b = b_index[i], res = b >= 0 ? parent(reco_mc_index[first_track[i]], mc, parents) : -1;
    if (res < 0) { out.push_back(-999.f); continue; }
    const TVector3 decay(mc[res].vertex.x, mc[res].vertex.y, mc[res].vertex.z);
    const TVector3 p(mc[b].momentum.x, mc[b].momentum.y, mc[b].momentum.z);
    out.push_back(time_ps(decay - production(b, mc, parents), p, mass));
  }
  return out;
}

}  // namespace FCCAnalyses::BDecayTime

#endif
