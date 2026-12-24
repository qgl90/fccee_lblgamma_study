// Author: Renato Quagliani (rquaglia@cern.ch)
//
// ECAL response for a cluster of final-state MC photons: geometry, merging, energy and direction smearing.
// Shared by the whole-event emulation (calo_container.h). Depends only on edm4hep and ROOT, on no decay chain.
//
// Extracted from analysis/studies/calo_emulation.h and photon_smearing.h, which stay frozen for the published
// per-candidate numbers. With direction_reference = flight the results are bit-for-bit those of that code.
//
// Energy:    sigma_E^2 = stochastic^2 E + constant^2 E^2 + electronics^2  (E in GeV)
// Direction: one of
//   angular_model 1, 2   theta/phi formulas of the upstream IDEA / ALFA cards (Delphes PR #226)
//   angular_a >= 0       1e-3 sqrt(a^2/E + b^2/E^2 + c^2) rad on each of the two transverse axes (a, b, c in mrad)
//   tower, angular < 0   uniform inside the eta-phi tower (Delphes SmearTowerCenter, central IDEA card)
//   angular > 0          constant, rad
// direction_reference: the unsmeared photon direction
//   0 flight   true momentum direction (v1-v3 emulation; ideal for displaced photons)
//   1 impact   line from the detector origin to the ECAL impact point, which is what Delphes reports: a photon from
//              a displaced vertex is reconstructed as if it came from the origin. Tower binning and the acceptance
//              use the same direction.
#ifndef RADIATIVE_B_CALO_RESPONSE_H
#define RADIATIVE_B_CALO_RESPONSE_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"

namespace FCCAnalyses::CaloResponse {

using ROOT::VecOps::RVec;
using edm4hep::MCParticleData;

// Field order = scenarios.py FIELDS, which writes this struct as a positional initialiser.
struct Design {
  double stochastic, constant, electronics;
  double angular, angular_a, angular_b, angular_c;
  int angular_model;            // 0 generic, 1 upstream IDEA card, 2 ALFA card
  int direction_reference;      // 0 flight, 1 impact
  int merge_mode;               // 0 tower (eta-phi bin), 1 distance at the ECAL face
  double merge_size;            // tower size, or distance in mm
  double threshold;             // GeV, on the selected photon list only
  double energy_max;            // GeV, idem
  double ecal_min_significance; // clusters with E <= this x sigma_E are not reconstructed
  double efficiency;            // on the selected photon list only (as the Delphes PhotonEfficiency module)
  double eta_max;
  double geometry_r, geometry_z;  // ECAL front face, mm
  int pointing_model;           // 0 off, 1 upstream IDEA card, 2 ALFA card
  int truth_pool;               // 1 all final-state photons, 0 only photons linked to an input photon + pi0/eta siblings
  int content_seed;             // 1 seed from the event's MC photons, 0 legacy seed from the event_entry column
  uint64_t tag;                 // random stream of the design
};

struct Vec3 { double x = 0., y = 0., z = 0.; };
inline double norm(const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
inline double eta_of(const Vec3& v) {
  const double pt = std::hypot(v.x, v.y);
  return pt > 0. ? std::asinh(v.z / pt) : std::numeric_limits<double>::quiet_NaN();
}

// ---------------------------------------------------------------- random numbers
inline uint64_t mix(uint64_t x) {
  x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL;
  x ^= x >> 27; x *= 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}
inline uint64_t seed_for(uint64_t event_key, int photon_index, uint64_t tag) {
  return mix(event_key * 0x9E3779B97F4A7C15ULL +
             (uint64_t)(photon_index + 0x10001) * 0xC2B2AE3D27D4EB4FULL + tag * 0x165667B19E3779F9ULL);
}
inline double uniform01(uint64_t& state) {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return (state >> 11) * (1.0 / 9007199254740992.0);
}
inline std::pair<double, double> gauss2(uint64_t& state) {
  const double u1 = std::max(uniform01(state), 1e-300);
  const double u2 = uniform01(state);
  const double r = std::sqrt(-2.0 * std::log(u1));
  return {r * std::cos(2.0 * M_PI * u2), r * std::sin(2.0 * M_PI * u2)};
}
// Event key from the momenta of all final-state MC photons: the same event gets the same random numbers whatever the
// thread count, chunking, file path or skimming. (rdfentry_ is not the input entry with implicit multithreading.)
inline uint64_t event_key(const RVec<MCParticleData>& mc) {
  uint64_t h = 0x243F6A8885A308D3ULL ^ mc.size();
  for (const auto& p : mc) {
    if (p.PDG != 22 || p.generatorStatus != 1) continue;
    for (double value : {double(p.momentum.x), double(p.momentum.y), double(p.momentum.z)}) {
      uint64_t bits;
      std::memcpy(&bits, &value, sizeof bits);
      h = mix(h * 0x9E3779B97F4A7C15ULL + bits);
    }
  }
  return h;
}

// ---------------------------------------------------------------- geometry
inline Vec3 momentum(const MCParticleData& p) {
  return {double(p.momentum.x), double(p.momentum.y), double(p.momentum.z)};
}
inline double energy_of(const MCParticleData& p) { return norm(momentum(p)); }

// Straight line from the production vertex to the ECAL front face: barrel radius R, endcaps at |z| = Z (mm).
inline Vec3 impact(const MCParticleData& p, double R, double Z) {
  const double vx = p.vertex.x, vy = p.vertex.y, vz = p.vertex.z, e = energy_of(p);
  const double ux = p.momentum.x / e, uy = p.momentum.y / e, uz = p.momentum.z / e;
  const double a = ux * ux + uy * uy, b = 2. * (vx * ux + vy * uy), c = vx * vx + vy * vy - R * R;
  double t = a > 1e-12 ? (-b + std::sqrt(std::max(b * b - 4. * a * c, 0.))) / (2. * a) : 1e12;
  if (std::abs(vz + t * uz) > Z) t = ((uz > 0 ? Z : -Z) - vz) / uz;
  return {vx + t * ux, vy + t * uy, vz + t * uz};
}
inline bool starts_inside(const MCParticleData& p, const Design& d) {
  return std::hypot(double(p.vertex.x), double(p.vertex.y)) < d.geometry_r &&
         std::abs(double(p.vertex.z)) < d.geometry_z;
}
// Direction that defines the photon's tower and acceptance.
inline Vec3 reference_vector(const MCParticleData& p, const Design& d) {
  return d.direction_reference == 1 ? impact(p, d.geometry_r, d.geometry_z) : momentum(p);
}
// The cards divide pi into int(pi / size) phi bins; the flight reference keeps the plain bin size of v1-v3.
inline double phi_bin(const Design& d) {
  return d.direction_reference == 1 ? M_PI / std::floor(M_PI / d.merge_size) : d.merge_size;
}
inline std::pair<long, long> tower_of(const Vec3& v, const Design& d) {
  return {(long)std::floor(eta_of(v) / d.merge_size), (long)std::floor(std::atan2(v.y, v.x) / phi_bin(d))};
}

// ---------------------------------------------------------------- resolutions
inline double sigma_energy(double e, const Design& d) {
  return e > 0. ? std::sqrt(d.stochastic * d.stochastic * e + d.constant * d.constant * e * e +
                            d.electronics * d.electronics) : 0.;
}
inline double abc_mrad(double a, double b, double c, double e) {
  return 1e-3 * std::sqrt(a * a / e + b * b / (e * e) + c * c);
}
// PhotonThetaResolutionFormula / PhotonPhiResolutionFormula; eta = tower centre, energy = measured energy.
inline std::pair<double, double> card_angular_sigma(int model, double eta, double e) {
  const double ae = std::abs(eta);
  if (!(e > 0.) || !std::isfinite(eta)) return {0., 0.};
  if (model == 1) {  // config/delphes/card_IDEA_pr226_0f85523.tcl
    if (ae <= 0.88) return {abc_mrad(0.78, 0.68, 0.07, e), abc_mrad(0.85, 1.20, 0.12, e)};
    if (ae <= 3.0) return {abc_mrad(0.73, 0., 0.10, e), abc_mrad(1.62, 0., 0.18 + 0.06 * std::pow(ae, 2.98), e)};
  } else if (model == 2 && ae <= 2.4) {  // config/delphes/card_ALFA_pr226_0f85523_tclns.tcl
    return {abc_mrad(0.80, 0.52, 0.15, e), abc_mrad(0.84, 0.56, 0.15, e)};
  }
  return {0., 0.};
}
// PhotonPointing formulas; delta = angle between the true flight direction and the impact direction.
inline std::pair<double, double> card_pointing_sigma(int model, double eta, double e, double delta) {
  const double ae = std::abs(eta);
  if (!(e > 0.) || !std::isfinite(eta) || !std::isfinite(delta)) return {0., 0.};
  if (model == 1 && ae <= 3.0) return {abc_mrad(111.9, 0., 21.0, e), abc_mrad(139.4, 0., 23.8, e)};
  if (model == 2 && ae <= 2.4) {  // GRAiNITA inverted pointing
    const double c = ae <= 0.91 ? std::abs(std::tanh(eta)) : 0.7211, x = 10. * delta;
    const auto sigma = [&](double a, double b, double f, double k, double p) {
      const double tail = k * std::pow(x, p);
      return 1e-3 * std::sqrt(a * a / e + (b / e) * (b / e) + f * f + tail * tail);
    };
    return {sigma(27.2359 + 11.5932 * c, 33.7430 - 8.2470 * c, -2.4053 + 13.1219 * c, 12.3425 - 3.3200 * c,
                  1.0302 + 0.5491 * c),
            std::cosh(eta) * sigma(28.7741 + 3.0523 * c, 32.1703 - 2.6984 * c, -1.1921 + 4.5678 * c,
                                   11.6720 + 0.5006 * c, 1.0873 + 0.1168 * c)};
  }
  return {0., 0.};
}

// ---------------------------------------------------------------- one cluster
struct Pointing {
  bool valid = false;
  double theta = 0., phi = 0., sigma_theta = 0., sigma_phi = 0.;
  Vec3 hit;
};
struct Measured {
  bool ok = false;
  double energy = 0.;
  Vec3 momentum;
  Pointing pointing;
};

inline std::pair<double, double> smear_angles(const Vec3& v, double sigma_theta, double sigma_phi, uint64_t& state) {
  const auto g = gauss2(state);
  const double theta = std::min(std::max(std::atan2(std::hypot(v.x, v.y), v.z) + g.first * sigma_theta, 1e-6),
                                M_PI - 1e-6);
  const double phi = std::atan2(v.y, v.x) + g.second * sigma_phi;
  return {theta, std::atan2(std::sin(phi), std::cos(phi))};
}
inline Vec3 unit(double theta, double phi) {
  return {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)};
}

// Measure the photons `members` as one cluster. ok = false if it is not reconstructed (no energy, or below the ECAL
// significance). Threshold and efficiency are not applied here: they select photons, not clusters.
inline Measured measure(const std::vector<int>& members, const RVec<MCParticleData>& mc, uint64_t state,
                        const Design& d) {
  Measured out;
  Vec3 flight, hit;  // sum of momenta; energy-weighted impact sum
  double e_true = 0.;
  for (int m : members) {
    const Vec3 p = momentum(mc[m]);
    const double e = norm(p);
    if (!(e > 0.)) continue;
    flight.x += p.x; flight.y += p.y; flight.z += p.z; e_true += e;
    const Vec3 h = impact(mc[m], d.geometry_r, d.geometry_z);
    hit.x += e * h.x; hit.y += e * h.y; hit.z += e * h.z;
  }
  if (!(e_true > 0.)) return out;
  const double energy = e_true + gauss2(state).first * sigma_energy(e_true, d);
  if (!(energy > 0.) || !std::isfinite(energy)) return out;
  if (d.ecal_min_significance > 0. && !(energy > d.ecal_min_significance * sigma_energy(energy, d))) return out;

  const Vec3& ref = d.direction_reference == 1 ? hit : flight;
  const double n = norm(ref);
  Vec3 dir{ref.x / n, ref.y / n, ref.z / n};
  const auto tower_centre_eta = [&](const Vec3& v) {
    return d.merge_mode == 0 ? (std::floor(eta_of(v) / d.merge_size) + 0.5) * d.merge_size : eta_of(v);
  };
  const std::pair<double, double> card =
      d.angular_model ? card_angular_sigma(d.angular_model, tower_centre_eta(ref), energy) : std::make_pair(0., 0.);
  const double sigma = d.angular_a >= 0. ? abc_mrad(d.angular_a, d.angular_b, d.angular_c, e_true) : d.angular;
  if (card.first > 0. && card.second > 0.) {  // the cards smear around the impact direction
    const auto a = smear_angles(hit, card.first, card.second, state);
    dir = unit(a.first, a.second);
  } else if (d.merge_mode == 0 && sigma < 0.) {
    const auto bin = tower_of(ref, d);
    const double eta = (bin.first + uniform01(state)) * d.merge_size;
    const double phi = (bin.second + uniform01(state)) * phi_bin(d);
    dir = unit(2. * std::atan(std::exp(-eta)), phi);
  } else if (sigma > 0.) {
    double ux = -dir.y, uy = dir.x, un = std::hypot(ux, uy);
    if (un < 1e-9) { ux = 1.; uy = 0.; un = 1.; }
    ux /= un; uy /= un;
    const Vec3 v{-dir.z * uy, dir.z * ux, dir.x * uy - dir.y * ux};
    const auto g = gauss2(state);
    dir.x += sigma * (g.first * ux + g.second * v.x);
    dir.y += sigma * (g.first * uy + g.second * v.y);
    dir.z += sigma * (g.second * v.z);
    const double nn = norm(dir);
    dir.x /= nn; dir.y /= nn; dir.z /= nn;
  }
  if (d.pointing_model > 0) {
    const double cosd = (flight.x * hit.x + flight.y * hit.y + flight.z * hit.z) / (norm(flight) * norm(hit));
    const auto s = card_pointing_sigma(d.pointing_model, tower_centre_eta(ref), energy,
                                       std::acos(std::min(1., std::max(-1., cosd))));
    if (s.first > 0. && s.second > 0.) {
      const auto a = smear_angles(flight, s.first, s.second, state);
      out.pointing = {true, a.first, a.second, s.first, s.second, {hit.x / e_true, hit.y / e_true, hit.z / e_true}};
    }
  }
  out.ok = true;
  out.energy = energy;
  out.momentum = {dir.x * energy, dir.y * energy, dir.z * energy};
  return out;
}

}  // namespace FCCAnalyses::CaloResponse

#endif
