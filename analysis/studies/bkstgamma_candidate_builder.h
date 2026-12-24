// Author: Renato Quagliani (rquaglia@cern.ch)
//
// B0 / Bs -> K*0(-> K pi) gamma candidate builder. Two opposite-charge tracks
// from all charged reconstructed particles: Delphes IDEA has no hadron PID, so
// both mass assignments (K+ pi- and pi+ K-) are tried and every assignment with
// m(K pi) inside the configurable K* window is kept, with its hypothesis
// recorded (+1: positive track is the kaon, K*0; -1: negative track is the
// kaon, anti-K*0). The vertex fit, flight and same-hemisphere conventions are
// those of the Bs -> mu mu gamma builder (bs_candidate_builder.h), reused here.
//
// The Bs -> phi(-> K+ K-) gamma chain (bs2phigamma_reco.py) reuses this builder with two kaon masses
// and one assignment.
//
// Candidates are built blind of truth; bkstgamma_candidate_truth.h labels them.
#ifndef BKSTGAMMA_STUDIES_BKSTGAMMA_CANDIDATE_BUILDER_H
#define BKSTGAMMA_STUDIES_BKSTGAMMA_CANDIDATE_BUILDER_H

#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "TVector3.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "edm4hep/TrackState.h"
#include "bs_candidate_builder.h"

namespace FCCAnalyses::BKstGammaBuilder {

using ROOT::VecOps::RVec;
using BsMuMuGammaBuilder::FourMomentum;
using BsMuMuGammaBuilder::add;
using BsMuMuGammaBuilder::with_mass;
using BsMuMuGammaBuilder::mass;

struct Config {
  double kaon_mass_gev = 0.493677;
  double pion_mass_gev = 0.13957039;
  double kst_mass_gev = 0.89555;
  double kst_half_window_gev = 0.1;
  double vertex_max_chi2 = 25.;
  double min_track_d0sig = 0.;
  double min_flight_xyz_mm = 0.;
  double min_vertex_flight_xyz_sig = 3.;
  double b_mass_min_gev = 4.5;
  double b_mass_max_gev = 6.5;
  bool require_same_hemisphere = true;
  // false: only "positive track = kaon", for two identical masses (phi -> K+ K-), where both would be the same pair
  bool both_mass_assignments = true;
  double b_energy_min_gev = 0.;  // 0: no cut
};

struct InputCounts {
  int n_plus = 0, n_minus = 0, n_photons = 0, has_pv = 0;
};

inline InputCounts inspect(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const RVec<edm4hep::TrackState>& tracks,
    const VertexingUtils::FCCAnalysesVertex& pv,
    const RVec<int>& selected_photons) {
  InputCounts out;
  const auto& pos = pv.vertex.position;
  out.has_pv = pv.vertex.primary == 1 && pv.ntracks >= 2 &&
               std::isfinite(pos.x) && std::isfinite(pos.y) &&
               std::isfinite(pos.z) ? 1 : 0;
  for (const auto& p : particles) {
    if (p.tracks_begin >= tracks.size() || p.tracks_begin >= p.tracks_end) continue;
    if (p.charge > 0) ++out.n_plus;
    if (p.charge < 0) ++out.n_minus;
  }
  for (int index : selected_photons)
    if (index >= 0 && static_cast<size_t>(index) < particles.size()) ++out.n_photons;
  return out;
}

struct Result {
  int n_track_pairs = 0, n_pairs_in_window = 0, n_vertex_fits = 0;
  int n_pairs_fit_good = 0, n_kst = 0;
  int n_bk_before_mass_window = 0, n_bk_before_hemisphere = 0, n_bk = 0;
  int pv_valid = 0, n_pv_tracks = 0;
  float thrust_value = -999.f;

  // K* slots: one per (fitted track pair, mass hypothesis) inside the window.
  std::vector<int> kst_kaon_index, kst_pion_index, kst_hypothesis;
  std::vector<float> kst_mass, kst_pt, kst_px, kst_py, kst_pz, kst_energy;
  std::vector<float> kst_vertex_x, kst_vertex_y, kst_vertex_z, kst_vertex_chi2;
  std::vector<float> kst_flight_xyz, kst_flight_xyz_sig;
  std::vector<float> kst_kaon_d0sig, kst_pion_d0sig;

  // B candidates: K* slot x selected photon.
  std::vector<int> bk_kst_slot, bk_kaon_index, bk_pion_index, bk_photon_index, bk_hypothesis;
  std::vector<float> bk_mass, bk_pt, bk_energy, bk_kst_mass;
  std::vector<float> bk_px, bk_py, bk_pz;
  std::vector<float> bk_photon_energy;
  std::vector<int> bk_same_hemisphere;
};

inline float cos_to_thrust(const FourMomentum& p, const RVec<float>& thrust) {
  if (thrust.size() < 4) return -999.f;
  const double norm = std::hypot(std::hypot(thrust[1], thrust[2]), thrust[3]);
  const double pnorm = std::hypot(std::hypot(p.px, p.py), p.pz);
  return norm > 0. && pnorm > 0. ?
      static_cast<float>((p.px * thrust[1] + p.py * thrust[2] + p.pz * thrust[3]) / (pnorm * norm)) : -999.f;
}

inline Result build(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const RVec<edm4hep::TrackState>& tracks,
    const VertexingUtils::FCCAnalysesVertex& pv,
    const RVec<bool>& primary_track_mask,
    const RVec<int>& selected_photons,
    const RVec<float>& thrust,
    const Config& config) {
  Result out;
  if (!thrust.empty()) out.thrust_value = thrust[0];
  out.n_pv_tracks = pv.ntracks;
  const auto& pos = pv.vertex.position;
  out.pv_valid = pv.vertex.primary == 1 && pv.ntracks >= 2 &&
                 std::isfinite(pos.x) && std::isfinite(pos.y) && std::isfinite(pos.z) ? 1 : 0;

  // Vertex conventions of the Bs builder; its dimuon mass window stays disabled.
  BsMuMuGammaBuilder::Config fit_config;
  fit_config.vertex_max_chi2 = config.vertex_max_chi2;
  fit_config.min_track_d0sig = config.min_track_d0sig;
  fit_config.min_flight_xyz_mm = config.min_flight_xyz_mm;
  fit_config.min_vertex_flight_xyz_sig = config.min_vertex_flight_xyz_sig;

  const auto in_window = [&](float m) {
    return std::isfinite(m) && std::abs(m - config.kst_mass_gev) < config.kst_half_window_gev;
  };
  const auto reco_vec = [&](int i) {
    return TVector3(particles[i].momentum.x, particles[i].momentum.y, particles[i].momentum.z);
  };
  std::vector<int> charged;
  for (size_t i = 0; i < particles.size(); ++i) {
    const auto& p = particles[i];
    if (p.charge != 0 && p.tracks_begin < tracks.size() && p.tracks_begin < p.tracks_end)
      charged.push_back(static_cast<int>(i));
  }
  for (int i : charged) {
    if (particles[i].charge <= 0) continue;
    for (int j : charged) {
      if (particles[j].charge >= 0) continue;
      ++out.n_track_pairs;
      // Prefilter with the measured momenta: at least one hypothesis near the K*.
      const bool pre_plus_k = in_window(mass(add(with_mass(reco_vec(i), config.kaon_mass_gev),
                                                 with_mass(reco_vec(j), config.pion_mass_gev))));
      const bool pre_minus_k = in_window(mass(add(with_mass(reco_vec(i), config.pion_mass_gev),
                                                  with_mass(reco_vec(j), config.kaon_mass_gev))));
      if (!pre_plus_k && !pre_minus_k) continue;
      ++out.n_pairs_in_window;
      const auto fit = BsMuMuGammaBuilder::fit_dimuon(particles, tracks, pv, primary_track_mask, i, j, fit_config);
      if (fit.fit_attempted) ++out.n_vertex_fits;
      if (!fit.valid || !fit.good) continue;
      ++out.n_pairs_fit_good;
      for (int hyp : {+1, -1}) {
        if (hyp < 0 && !config.both_mass_assignments) continue;
        const double m_plus = hyp > 0 ? config.kaon_mass_gev : config.pion_mass_gev;
        const double m_minus = hyp > 0 ? config.pion_mass_gev : config.kaon_mass_gev;
        const FourMomentum kst = add(with_mass(fit.plus_momentum, m_plus), with_mass(fit.minus_momentum, m_minus));
        const float kmass = mass(kst);
        if (!in_window(kmass)) continue;
        const int slot = static_cast<int>(out.kst_mass.size());
        out.kst_kaon_index.push_back(hyp > 0 ? i : j);
        out.kst_pion_index.push_back(hyp > 0 ? j : i);
        out.kst_hypothesis.push_back(hyp);
        out.kst_mass.push_back(kmass);
        out.kst_pt.push_back(static_cast<float>(std::hypot(kst.px, kst.py)));
        out.kst_px.push_back(kst.px); out.kst_py.push_back(kst.py);
        out.kst_pz.push_back(kst.pz); out.kst_energy.push_back(kst.energy);
        out.kst_vertex_x.push_back(fit.x); out.kst_vertex_y.push_back(fit.y);
        out.kst_vertex_z.push_back(fit.z); out.kst_vertex_chi2.push_back(fit.chi2);
        out.kst_flight_xyz.push_back(fit.flight_xyz); out.kst_flight_xyz_sig.push_back(fit.flight_xyz_sig);
        out.kst_kaon_d0sig.push_back(hyp > 0 ? fit.plus_d0sig : fit.minus_d0sig);
        out.kst_pion_d0sig.push_back(hyp > 0 ? fit.minus_d0sig : fit.plus_d0sig);
        ++out.n_kst;
        for (int g : selected_photons) {
          if (g < 0 || static_cast<size_t>(g) >= particles.size()) continue;
          const auto& gamma = particles[g];
          const FourMomentum photon = {gamma.momentum.x, gamma.momentum.y, gamma.momentum.z, gamma.energy};
          const FourMomentum b = add(kst, photon);
          const float bmass = mass(b);
          ++out.n_bk_before_mass_window;
          if (!std::isfinite(bmass) || bmass < config.b_mass_min_gev || bmass > config.b_mass_max_gev) continue;
          if (b.energy < config.b_energy_min_gev) continue;
          ++out.n_bk_before_hemisphere;
          // Sign-invariant same-hemisphere rule, as in the Bs builder.
          const float kc = cos_to_thrust(kst, thrust), gc = cos_to_thrust(photon, thrust);
          const bool same = kc != -999.f && gc != -999.f && kc * gc > 0.f;
          if (config.require_same_hemisphere && !same) continue;
          ++out.n_bk;
          out.bk_kst_slot.push_back(slot);
          out.bk_kaon_index.push_back(hyp > 0 ? i : j);
          out.bk_pion_index.push_back(hyp > 0 ? j : i);
          out.bk_photon_index.push_back(g);
          out.bk_hypothesis.push_back(hyp);
          out.bk_mass.push_back(bmass);
          out.bk_pt.push_back(static_cast<float>(std::hypot(b.px, b.py)));
          out.bk_energy.push_back(b.energy);
          out.bk_kst_mass.push_back(kmass);
          out.bk_px.push_back(b.px); out.bk_py.push_back(b.py); out.bk_pz.push_back(b.pz);
          out.bk_photon_energy.push_back(gamma.energy);
          out.bk_same_hemisphere.push_back(same ? 1 : 0);
        }
      }
    }
  }
  return out;
}

}  // namespace FCCAnalyses::BKstGammaBuilder

#endif
