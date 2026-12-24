// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Bs -> gamma gamma candidate builder. Pure-calorimeter channel: diphoton
// candidates from the Delphes Photon collection (perfect photon ID
// assumption consistent with the rest of the radiative-B programme; a
// pi0/jet->photon misID scenario belongs upstream as a named scenario).
// Candidates are built blind of truth; labels come from
// b2gammagamma_candidate_truth.h. No vertex/flight information exists for
// this final state at this stage.
#ifndef B2GAMGAM_STUDIES_B2GAMGAM_CANDIDATE_BUILDER_H
#define B2GAMGAM_STUDIES_B2GAMGAM_CANDIDATE_BUILDER_H

#include <cmath>
#include <utility>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/ReconstructedParticleData.h"

namespace FCCAnalyses::B2GammaGammaBuilder {

using ROOT::VecOps::RVec;

struct InputCounts {
  int n_photons = 0;
};

inline InputCounts inspect(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const RVec<int>& selected_photons) {
  InputCounts out;
  for (int index : selected_photons) {
    if (index >= 0 && static_cast<size_t>(index) < particles.size())
      ++out.n_photons;
  }
  return out;
}

struct Result {
  int n_pairs = 0;
  int n_gg_before_mass_window = 0;
  int n_gg_before_hemisphere = 0;
  int n_gg = 0;
  float thrust_value = -999.f, thrust_x = -999.f;
  float thrust_y = -999.f, thrust_z = -999.f;

  // One slot per accepted diphoton candidate. Indices refer to the
  // original ReconstructedParticles collection. photon1 is the more energetic
  // one only with Config::order_by_energy; otherwise the input order is kept,
  // and the Delphes photon list is not sorted by energy.
  std::vector<int> gg_photon1_index, gg_photon2_index;
  std::vector<float> gg_mass, gg_pt, gg_energy;
  std::vector<float> gg_px, gg_py, gg_pz;
  std::vector<float> gg_photon1_px, gg_photon1_py, gg_photon1_pz,
      gg_photon1_energy;
  std::vector<float> gg_photon2_px, gg_photon2_py, gg_photon2_pz,
      gg_photon2_energy;
  // Pair kinematics: opening angle and energy asymmetry; pi0/GGP supression
  // diagnostics downstream.
  std::vector<float> gg_opening_angle, gg_energy_asymmetry;
  std::vector<int> gg_same_hemisphere;
  std::vector<float> gg_photon1_thrust_cos, gg_photon2_thrust_cos;
};

struct Config {
  // Analysis choices, loaded from config/b2gammagamma_reco*.json.
  // Detector-response assumptions live upstream in the Delphes
  // card/EDM4hep production.
  double gammagamma_mass_min_gev = 4.0;
  double gammagamma_mass_max_gev = 6.5;
  bool require_same_hemisphere = true;
  // Off reproduces every result before 2026-12-24, including the inputs the
  // frozen BDTs were trained on.
  bool order_by_energy = false;
};

inline Result build(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const RVec<int>& selected_photons,
    const RVec<float>& thrust,
    const Config& config) {
  Result out;
  if (thrust.size() >= 4) {
    out.thrust_value = thrust[0];
    out.thrust_x = thrust[1];
    out.thrust_y = thrust[2];
    out.thrust_z = thrust[3];
  }
  const double tnorm = thrust.size() >= 4 ?
      std::hypot(std::hypot(thrust[1], thrust[2]), thrust[3]) : 0.;
  const auto thrust_cos = [&](const edm4hep::ReconstructedParticleData& p) {
    const double pnorm = std::hypot(std::hypot(p.momentum.x, p.momentum.y),
                                    p.momentum.z);
    return tnorm > 0. && pnorm > 0. ?
        static_cast<float>((p.momentum.x * thrust[1] +
                            p.momentum.y * thrust[2] +
                            p.momentum.z * thrust[3]) / (pnorm * tnorm)) :
        -999.f;
  };

  for (size_t a = 0; a < selected_photons.size(); ++a) {
    const int first = selected_photons[a];
    if (first < 0 || static_cast<size_t>(first) >= particles.size()) continue;
    for (size_t b = a + 1; b < selected_photons.size(); ++b) {
      int i = first, j = selected_photons[b];
      if (j < 0 || static_cast<size_t>(j) >= particles.size()) continue;
      if (config.order_by_energy && particles[j].energy > particles[i].energy)
        std::swap(i, j);
      const auto& g1 = particles[i];
      const auto& g2 = particles[j];
      ++out.n_pairs;
      const double px = g1.momentum.x + g2.momentum.x;
      const double py = g1.momentum.y + g2.momentum.y;
      const double pz = g1.momentum.z + g2.momentum.z;
      const double energy = g1.energy + g2.energy;
      const double m2 = energy * energy - px * px - py * py - pz * pz;
      const float m = m2 > 0. ? static_cast<float>(std::sqrt(m2)) : -999.f;
      ++out.n_gg_before_mass_window;
      if (!std::isfinite(m) || m < config.gammagamma_mass_min_gev ||
          m > config.gammagamma_mass_max_gev) continue;
      ++out.n_gg_before_hemisphere;
      // Sign-invariant hemisphere rule: the two photons must be in the
      // same hemisphere as each other (thrust axis sign is arbitrary).
      const float c1 = thrust_cos(g1), c2 = thrust_cos(g2);
      const bool same_hemisphere =
          c1 != -999.f && c2 != -999.f && c1 * c2 > 0.f;
      if (config.require_same_hemisphere && !same_hemisphere) continue;
      ++out.n_gg;
      out.gg_photon1_index.push_back(i);
      out.gg_photon2_index.push_back(j);
      out.gg_mass.push_back(m);
      out.gg_pt.push_back(static_cast<float>(std::hypot(px, py)));
      out.gg_energy.push_back(energy);
      out.gg_px.push_back(px);
      out.gg_py.push_back(py);
      out.gg_pz.push_back(pz);
      out.gg_photon1_px.push_back(g1.momentum.x);
      out.gg_photon1_py.push_back(g1.momentum.y);
      out.gg_photon1_pz.push_back(g1.momentum.z);
      out.gg_photon1_energy.push_back(g1.energy);
      out.gg_photon2_px.push_back(g2.momentum.x);
      out.gg_photon2_py.push_back(g2.momentum.y);
      out.gg_photon2_pz.push_back(g2.momentum.z);
      out.gg_photon2_energy.push_back(g2.energy);
      const double n1 = std::hypot(std::hypot(g1.momentum.x, g1.momentum.y),
                                   g1.momentum.z);
      const double n2 = std::hypot(std::hypot(g2.momentum.x, g2.momentum.y),
                                   g2.momentum.z);
      const double dot = n1 > 0. && n2 > 0. ?
          (g1.momentum.x * g2.momentum.x + g1.momentum.y * g2.momentum.y +
           g1.momentum.z * g2.momentum.z) / (n1 * n2) : -999.;
      out.gg_opening_angle.push_back(
          dot > -2. ? static_cast<float>(
              std::acos(std::min(1.0, std::max(-1.0, dot)))) : -999.f);
      out.gg_energy_asymmetry.push_back(
          energy > 0. ?
              static_cast<float>(std::abs(g1.energy - g2.energy) / energy) :
              -999.f);
      out.gg_same_hemisphere.push_back(same_hemisphere ? 1 : 0);
      out.gg_photon1_thrust_cos.push_back(c1);
      out.gg_photon2_thrust_cos.push_back(c2);
    }
  }
  return out;
}

}  // namespace FCCAnalyses::B2GammaGammaBuilder

#endif
