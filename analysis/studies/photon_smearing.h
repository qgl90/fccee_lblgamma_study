// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Plug-and-play photon resolution smearing for the radiative-B programme,
// following the same truth-rebuild approach as the Clermont combiner
// (LeafSmearing): for each candidate photon the matched MC photon is taken,
// its energy smeared with resolution
//   sigma(E)^2 = stochastic^2 * E + constant^2 * E^2 + electronics^2
// and its direction rotated by an isotropic Gaussian angular noise
// (noise on the two axes orthogonal to the direction). The smeared photon
// re-enters the candidate mass recomputation; tracking-based parts (dimuon
// vertex, momenta) are untouched.
//
// Multiple scenarios are emulated in one run: the python driver issues one
// Define per scenario name with its parameter tuple; nominal candidates are
// never modified. Seeding is deterministic per (event, photon, scenario),
// so reruns reproduce bit-for-bit and scenarios are statistically
// independent.
//
// Candidates whose photon has no unique MC match get -999 for the smeared
// mass (truth-rebuild is impossible; degrade-only scenarios via the reco
// energy are a separate named approach if ever needed).
#ifndef RADIATIVE_B_PHOTON_SMEARING_H
#define RADIATIVE_B_PHOTON_SMEARING_H

#include <cmath>
#include <cstdint>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"
#include "bs_candidate_truth.h"
#include "bs_candidate_builder.h"
#include "b2gammagamma_candidate_truth.h"
#include "b2gammagamma_candidate_builder.h"
#include "lb_candidate_truth.h"
#include "lb_candidate_builder.h"

namespace FCCAnalyses::PhotonSmearing {

using ROOT::VecOps::RVec;

struct Params {
  double stochastic = -1.;   // term sqrt(stochastic^2 * E), sqrt(E) law
  double constant = -1.;     // term constant * E
  double electronics = -1.;  // term electronics, GeV (noise floor)
  double angular = -1.;      // angular noise sigma, radians; <0 disables
};

// splitmix64 finalizer: deterministic per-event generator-free seed.
inline uint64_t seed_for(uint64_t event_entry, int photon_index,
                         uint64_t scenario_tag) {
  uint64_t x = event_entry * 0x9E3779B97F4A7C15ULL +
               (uint64_t)(photon_index + 0x10001) * 0xC2B2AE3D27D4EB4FULL +
               scenario_tag * 0x165667B19E3779F9ULL;
  x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL;
  x ^= x >> 27; x *= 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}

inline double uniform01(uint64_t& state) {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return ((state >> 11) * (1.0 / 9007199254740992.0));
}

inline std::pair<double, double> gauss2(uint64_t& state) {
  const double u1 = std::max(uniform01(state), 1e-300);
  const double u2 = uniform01(state);
  const double r = std::sqrt(-2.0 * std::log(u1));
  return {r * std::cos(2.0 * M_PI * u2), r * std::sin(2.0 * M_PI * u2)};
}

struct SmearedPhoton {
  double px = 0., py = 0., pz = 0., energy = 0.;
  bool ok = false;
};

// Smear the matched MC photon (massless) for reco index `ridx` if the
// per-reco unique association says it is a photon.
inline SmearedPhoton smear_one(int ridx,
                               const RVec<int>& reco_mc_index,
                               const RVec<edm4hep::MCParticleData>& mc,
                               uint64_t event_entry, uint64_t scenario_tag,
                               const Params& p) {
  SmearedPhoton out;
  if (ridx < 0 || ridx >= (int)reco_mc_index.size()) return out;
  const int mi = reco_mc_index[ridx];
  if (mi < 0 || mi >= (int)mc.size() || mc[mi].PDG != 22) return out;
  const double tx = mc[mi].momentum.x, ty = mc[mi].momentum.y,
               tz = mc[mi].momentum.z;
  double energy = std::sqrt(tx * tx + ty * ty + tz * tz);
  if (energy <= 0.) return out;
  uint64_t state = seed_for(event_entry, ridx, scenario_tag);
  if (p.stochastic >= 0. || p.constant >= 0. || p.electronics >= 0.) {
    const double s = std::max(p.stochastic, 0.),
                 c = std::max(p.constant, 0.), e = std::max(p.electronics, 0.);
    const double rel = std::sqrt(s * s / energy + c * c +
                                 e * e / (energy * energy));
    energy *= 1.0 + gauss2(state).first * rel;
    if (!(energy > 0.) || !std::isfinite(energy)) return out;
  }
  double dx = tx, dy = ty, dz = tz;
  if (p.angular > 0.) {
    // two axes orthogonal to the photon direction
    const double n = std::sqrt(tx * tx + ty * ty + tz * tz);
    double ux = -ty, uy = tx, uz = 0.;
    double un = std::hypot(ux, uy);
    if (un < 1e-9) { ux = 1.; uy = 0.; uz = 0.; un = 1.; }
    ux /= un; uy /= un;
    const double vx = (ty * uz - tz * uy) / n,
                 vy = (tz * ux - tx * uz) / n,
                 vz = (tx * uy - ty * ux) / n;
    const auto g = gauss2(state);
    dx = tx + g.first * p.angular * n * ux + g.second * p.angular * n * vx;
    dy = ty + g.first * p.angular * n * uy + g.second * p.angular * n * vy;
    dz = tz + g.first * p.angular * n * uz + g.second * p.angular * n * vz;
    const double dn = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (!(dn > 0.) || !std::isfinite(dn)) return out;
    dx /= dn; dy /= dn; dz /= dn;   // direction unit vector
    out.px = dx * energy; out.py = dy * energy; out.pz = dz * energy;
  } else {
    const double n = std::sqrt(tx * tx + ty * ty + tz * tz);
    out.px = tx / n * energy; out.py = ty / n * energy; out.pz = tz / n * energy;
  }
  out.energy = energy;
  out.ok = true;
  return out;
}

inline float mass_of(double px, double py, double pz, double e) {
  const double m2 = e * e - px * px - py * py - pz * pz;
  return m2 > 0. ? static_cast<float>(std::sqrt(m2)) : -999.f;
}

// Bs -> mu+ mu- gamma: recompute m(mumu, gamma_smeared) per candidate.
inline RVec<float> smeared_mumu_masses(
    const BsMuMuGammaBuilder::Result& candidates,
    const BsMuMuGammaTruth::Labels& labels,
    const RVec<edm4hep::MCParticleData>& mc,
    uint64_t event_entry, double stochastic, double constant,
    double electronics, double angular) {
  const Params p{stochastic, constant, electronics, angular};
  RVec<float> out;
  out.reserve(candidates.bs_mass.size());
  for (size_t i = 0; i < candidates.bs_mass.size(); ++i) {
    const int slot = candidates.bs_dimuon_slot[i];
    const SmearedPhoton g = smear_one(candidates.bs_photon_index[i],
                                      labels.reco_mc_index, mc, event_entry,
                                      0xB5A1ULL, p);
    if (!g.ok) { out.push_back(-999.f); continue; }
    out.push_back(mass_of(candidates.dimuon_px[slot] + g.px,
                          candidates.dimuon_py[slot] + g.py,
                          candidates.dimuon_pz[slot] + g.pz,
                          candidates.dimuon_energy[slot] + g.energy));
  }
  return out;
}

// Bs -> gamma gamma: recompute m(gamma1_smeared, gamma2_smeared).
inline RVec<float> smeared_gg_masses(
    const B2GammaGammaBuilder::Result& candidates,
    const B2GammaGammaTruth::Labels& labels,
    const RVec<edm4hep::MCParticleData>& mc,
    uint64_t event_entry, double stochastic, double constant,
    double electronics, double angular) {
  const Params p{stochastic, constant, electronics, angular};
  RVec<float> out;
  out.reserve(candidates.gg_mass.size());
  for (size_t i = 0; i < candidates.gg_mass.size(); ++i) {
    const SmearedPhoton g1 = smear_one(candidates.gg_photon1_index[i],
                                       labels.reco_mc_index, mc, event_entry,
                                       0xB5B1ULL, p);
    const SmearedPhoton g2 = smear_one(candidates.gg_photon2_index[i],
                                       labels.reco_mc_index, mc, event_entry,
                                       0xB5B2ULL, p);
    if (!g1.ok || !g2.ok) { out.push_back(-999.f); continue; }
    out.push_back(mass_of(g1.px + g2.px, g1.py + g2.py, g1.pz + g2.pz,
                          g1.energy + g2.energy));
  }
  return out;
}

// Lambda_b -> Lambda gamma: recompute m(Lambda_fitted, photon_smeared) per
// candidate. Direct-photon candidates (lb_photon2_index < 0) smear one
// photon; eta->gamma gamma neutral candidates smear both.
inline RVec<float> smeared_lb_masses(
    const LbCandidateBuilder::Result& candidates,
    const LbCandidateTruth::Labels& labels,
    const RVec<edm4hep::MCParticleData>& mc,
    uint64_t event_entry, double stochastic, double constant,
    double electronics, double angular) {
  const Params p{stochastic, constant, electronics, angular};
  RVec<float> out;
  out.reserve(candidates.lb_mass.size());
  for (size_t i = 0; i < candidates.lb_mass.size(); ++i) {
    const int slot = candidates.lb_lambda_slot[i];
    const SmearedPhoton g1 = smear_one(candidates.lb_photon_index[i],
                                       labels.reco_mc_index, mc, event_entry,
                                       0xABC1ULL, p);
    if (!g1.ok) { out.push_back(-999.f); continue; }
    double npx = g1.px, npy = g1.py, npz = g1.pz, ne = g1.energy;
    if (candidates.lb_photon2_index[i] >= 0) {
      const SmearedPhoton g2 = smear_one(candidates.lb_photon2_index[i],
                                         labels.reco_mc_index, mc, event_entry,
                                         0xABC2ULL, p);
      if (!g2.ok) { out.push_back(-999.f); continue; }
      npx += g2.px; npy += g2.py; npz += g2.pz; ne += g2.energy;
    }
    out.push_back(mass_of(candidates.lambda_px[slot] + npx,
                          candidates.lambda_py[slot] + npy,
                          candidates.lambda_pz[slot] + npz,
                          candidates.lambda_energy[slot] + ne));
  }
  return out;
}

}  // namespace FCCAnalyses::PhotonSmearing

#endif
