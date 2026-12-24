// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Calorimeter-design emulation for candidate neutrals (photons, merged pi0/eta).
//
// photon_smearing.h rebuilds a candidate photon from its unique MC photon.
// A Delphes photon made of two MC photons (a pi0 or eta whose photons fell
// in one 0.02 x 0.02 eta-phi tower) has two MC links, so it is not unique
// and those candidates were dropped (-999). This header rebuilds the
// neutral cluster from ALL its MC links, and decides per design which
// photons of the same pi0/eta parent merge:
//
//   1. L = MC photons linked to the reco neutral (MCRecoAssociations).
//   2. S = L plus the photon daughters of any pi0 (111) or eta (221) parent
//      of a photon in L (the siblings Delphes may have kept separate).
//   3. Seed = most energetic photon of L. A photon of S joins the seed's
//      cluster if, per design,
//        merge_mode "tower":    it lands in the same eta-phi bin of size
//                               merge_size (Delphes IDEA: 0.02; reproduces
//                               Delphes' own merging for 99.7% of pi0 on
//                               forced Lambda_b -> Lambda pi0, 1k events);
//        merge_mode "distance": its impact point on the ECAL front face
//                               (barrel r = 2250 mm, endcap |z| = 2500 mm,
//                               straight line from the production vertex)
//                               is within merge_size [mm] of the seed's.
//   4. Cluster energy = sum of true energies, smeared once with
//      sigma(E)^2 = stochastic^2 E + constant^2 E^2 + electronics^2;
//      direction = energy-weighted true direction + isotropic Gaussian
//      angular noise; in tower mode with angular < 0 the direction is
//      drawn uniformly inside the eta-phi tower, as the Delphes calorimeter
//      does (error = difference of two uniforms, 0.02/sqrt(6) = 8.2 mrad,
//      cf. 8.1 mrad from the stored calorimeter-hit positions). Clusters
//      below threshold [GeV] are not reconstructed.
//   5. The siblings left out form a partner cluster (same smearing and
//      threshold): m(cluster, partner) is what a pi0/eta veto would see.
//
// This is a truth-level emulation of the cluster topology of the candidate
// neutral and its own parent's photons only: overlaps with unrelated
// photons (jet activity) are not modelled, and it is not a regenerated
// Delphes sample. Seeding is deterministic per (event, reco index, design).
#ifndef RADIATIVE_B_CALO_EMULATION_H
#define RADIATIVE_B_CALO_EMULATION_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"
#include "photon_smearing.h"

namespace FCCAnalyses::CaloEmulation {

using ROOT::VecOps::RVec;
using PhotonSmearing::gauss2;
using PhotonSmearing::seed_for;

struct Design {
  double stochastic = 0.03, constant = 0.005, electronics = 0.002;
  double angular = -1.;     // rad; <0 disables direction noise
  int merge_mode = 0;       // 0 tower (eta-phi bin), 1 distance (mm)
  double merge_size = 0.02; // bin size or distance
  double threshold = 2.0;   // GeV, cluster energy after smearing
  uint64_t tag = 0;         // per-design random stream
  // Optional energy-dependent direction resolution (ALFA-card form):
  // sigma_theta = 1e-3 * sqrt(ang_a^2/E + ang_b^2/E^2 + ang_c^2) rad, E in GeV, a/b/c in mrad;
  // ang_a < 0 disables it (then `angular` applies).
  double ang_a = -1., ang_b = 0., ang_c = 0.;
  // Card-closure controls.  Defaults preserve the v3 emulation behaviour.
  double energy_max = std::numeric_limits<double>::infinity(); // selected-photon upper cut
  double ecal_min_significance = 0.; // Delphes ECalMinSignificance after energy smearing
  double efficiency = 1.;            // photon efficiency applied to selected list
  int angular_model = 0;             // 0 generic; 1 upstream IDEA card; 2 ALFA card
  double geometry_r = 2250.;         // ECAL front-face radius [mm] for impact point
  double geometry_z = 2500.;         // ECAL front-face half-length [mm]
  int pointing_model = 0;            // 0 off, 1 IDEA PR226 card, 2 ALFA PR226 card
};

struct Cluster {
  double px = 0., py = 0., pz = 0., energy = 0.;
  int n_photons = 0;        // MC photons merged into the candidate cluster
  bool ok = false;
  double partner_px = 0., partner_py = 0., partner_pz = 0., partner_energy = 0.;
  bool partner_ok = false;  // resolved sibling cluster above threshold
};

// Delphes PR226 photon pointing fields (Candidate::PositionError/DecayPosition
// -> TreeWriter Tower fields).  theta/phi are the vertex-agnostic pointing
// direction; sigma_* are their Gaussian resolutions; hit_* is the emulated
// impact point used as the line anchor.
struct Pointing {
  bool valid = false;
  double theta = 0., phi = 0., sigma_theta = 0., sigma_phi = 0.;
  double hit_x = 0., hit_y = 0., hit_z = 0.;
};

// Reco index -> linked MC indices, built once per event.
inline std::vector<std::vector<int>> links_by_reco(size_t n_reco,
                                                   const RVec<int>& assoc_reco,
                                                   const RVec<int>& assoc_mc,
                                                   size_t n_mc) {
  std::vector<std::vector<int>> out(n_reco);
  const size_t n = std::min(assoc_reco.size(), assoc_mc.size());
  for (size_t j = 0; j < n; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (r >= 0 && m >= 0 && (size_t)r < n_reco && (size_t)m < n_mc)
      out[r].push_back(m);
  }
  return out;
}

inline double energy_of(const edm4hep::MCParticleData& p) {
  return std::sqrt(double(p.momentum.x) * p.momentum.x +
                   double(p.momentum.y) * p.momentum.y +
                   double(p.momentum.z) * p.momentum.z);
}

// Impact on the ECAL front face (mm) of a straight photon from its vertex.
inline void impact(const edm4hep::MCParticleData& p, double R, double Z,
                   double& x, double& y, double& z) {
  const double vx = p.vertex.x, vy = p.vertex.y, vz = p.vertex.z;
  const double e = energy_of(p);
  const double ux = p.momentum.x / e, uy = p.momentum.y / e,
               uz = p.momentum.z / e;
  // barrel: |v + t u|_T = R
  const double a = ux * ux + uy * uy, b = 2. * (vx * ux + vy * uy),
               c = vx * vx + vy * vy - R * R;
  double t = a > 1e-12 ? (-b + std::sqrt(std::max(b * b - 4. * a * c, 0.))) / (2. * a)
                       : 1e12;
  if (std::abs(vz + t * uz) > Z) t = ((uz > 0 ? Z : -Z) - vz) / uz;
  x = vx + t * ux; y = vy + t * uy; z = vz + t * uz;
}

inline void impact(const edm4hep::MCParticleData& p, double& x, double& y,
                   double& z) {
  impact(p, 2250., 2500., x, y, z);
}

inline double sigma_energy(double energy, const Design& d) {
  if (!(energy > 0.)) return 0.;
  return std::sqrt(d.stochastic * d.stochastic * energy +
                   d.constant * d.constant * energy * energy +
                   d.electronics * d.electronics);
}

// Delphes PhotonTheta/PhiResolutionFormula for the two card models.
// eta is the tower-centre eta and energy is the reconstructed photon energy.
inline void card_angular_sigma(const Design& d, double eta, double energy,
                               double& sigma_theta, double& sigma_phi) {
  sigma_theta = 0.; sigma_phi = 0.;
  if (!(energy > 0.) || !std::isfinite(eta)) return;
  const double ae = std::abs(eta);
  if (d.angular_model == 1) {
    // config/delphes/card_IDEA_pr226_0f85523.tcl
    if (ae <= 0.88) {
      sigma_theta = 1e-3 * std::sqrt(0.78 * 0.78 / energy +
                                     0.68 * 0.68 / (energy * energy) +
                                     0.07 * 0.07);
      sigma_phi = 1e-3 * std::sqrt(0.85 * 0.85 / energy +
                                   1.20 * 1.20 / (energy * energy) +
                                   0.12 * 0.12);
    } else if (ae <= 3.0) {
      sigma_theta = 1e-3 * std::sqrt(0.73 * 0.73 / energy + 0.10 * 0.10);
      const double term = 0.18 + 0.06 * std::pow(ae, 2.98);
      sigma_phi = 1e-3 * std::sqrt(1.62 * 1.62 / energy + term * term);
    }
  } else if (d.angular_model == 2) {
    // config/delphes/card_ALFA_pr226_0f85523_tclns.tcl
    if (ae <= 2.4) {
      sigma_theta = 1e-3 * std::sqrt(0.80 * 0.80 / energy +
                                     0.52 * 0.52 / (energy * energy) +
                                     0.15 * 0.15);
      sigma_phi = 1e-3 * std::sqrt(0.84 * 0.84 / energy +
                                   0.56 * 0.56 / (energy * energy) +
                                   0.15 * 0.15);
    }
  }
}

// Delphes PR226 PhotonPointing formulas.  delta is the angle between the
// energy-weighted true flight vector and the energy-weighted impact vector.
inline void card_pointing_sigma(const Design& d, double eta, double energy,
                                double delta, double& sigma_theta_p,
                                double& sigma_phi_p) {
  sigma_theta_p = 0.; sigma_phi_p = 0.;
  if (!(energy > 0.) || !std::isfinite(eta) || !std::isfinite(delta)) return;
  const double ae = std::abs(eta);
  if (d.pointing_model == 1) {
    // config/delphes/card_IDEA_pr226_0f85523.tcl
    if (ae <= 3.0) {
      sigma_theta_p = 1e-3 * std::sqrt(111.9 * 111.9 / energy + 21.0 * 21.0);
      sigma_phi_p = 1e-3 * std::sqrt(139.4 * 139.4 / energy + 23.8 * 23.8);
    }
  } else if (d.pointing_model == 2) {
    // config/delphes/card_ALFA_pr226_0f85523_tclns.tcl (GRAiNITA inverted pointing)
    if (ae <= 0.91 || (ae > 0.91 && ae <= 2.4)) {
      const double c = ae <= 0.91 ? std::abs(std::tanh(eta)) : 0.7211;
      const double x = 10. * delta;
      const double theta_a = 27.2359 + 11.5932 * c;
      const double theta_b = 33.7430 - 8.2470 * c;
      const double theta_d = -2.4053 + 13.1219 * c;
      const double theta_k = 12.3425 - 3.3200 * c;
      const double theta_p = 1.0302 + 0.5491 * c;
      sigma_theta_p = 1e-3 * std::sqrt(
          theta_a * theta_a / energy + (theta_b / energy) * (theta_b / energy) +
          theta_d * theta_d + (theta_k * std::pow(x, theta_p)) *
              (theta_k * std::pow(x, theta_p)));
      const double phi_a = 28.7741 + 3.0523 * c;
      const double phi_b = 32.1703 - 2.6984 * c;
      const double phi_d = -1.1921 + 4.5678 * c;
      const double phi_k = 11.6720 + 0.5006 * c;
      const double phi_p = 1.0873 + 0.1168 * c;
      sigma_phi_p = std::cosh(eta) * 1e-3 * std::sqrt(
          phi_a * phi_a / energy + (phi_b / energy) * (phi_b / energy) +
          phi_d * phi_d + (phi_k * std::pow(x, phi_p)) *
              (phi_k * std::pow(x, phi_p)));
    }
  }
}

inline bool merged(const edm4hep::MCParticleData& seed,
                   const edm4hep::MCParticleData& other, const Design& d) {
  if (d.merge_mode == 0) {
    auto bin = [&](const edm4hep::MCParticleData& p, long& ie, long& ip) {
      const double pt = std::hypot(double(p.momentum.x), double(p.momentum.y));
      const double eta = std::asinh(p.momentum.z / pt);
      const double phi = std::atan2(p.momentum.y, p.momentum.x);
      ie = (long)std::floor(eta / d.merge_size);
      ip = (long)std::floor(phi / d.merge_size);
    };
    long e1, p1, e2, p2;
    bin(seed, e1, p1); bin(other, e2, p2);
    return e1 == e2 && p1 == p2;
  }
  double x1, y1, z1, x2, y2, z2;
  impact(seed, d.geometry_r, d.geometry_z, x1, y1, z1);
  impact(other, d.geometry_r, d.geometry_z, x2, y2, z2);
  return std::sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2) +
                   (z1 - z2) * (z1 - z2)) < d.merge_size;
}

// Smear a set of MC photons as one cluster; false if empty or below threshold.
inline bool smear_cluster(const std::vector<int>& members,
                          const RVec<edm4hep::MCParticleData>& mc,
                          uint64_t& state, const Design& d, double& px,
                          double& py, double& pz, double& energy,
                          Pointing* pointing = nullptr) {
  if (pointing) *pointing = Pointing{};
  double sx = 0., sy = 0., sz = 0., se = 0.;
  double ix = 0., iy = 0., iz = 0., impact_weight = 0.;
  const bool need_impact = d.angular_model != 0 || d.pointing_model != 0;
  for (int m : members) {
    const auto& p = mc[m];
    sx += p.momentum.x; sy += p.momentum.y; sz += p.momentum.z;
    const double e = energy_of(p);
    se += e;
    if (need_impact && e > 0.) {
      double x, y, z;
      impact(p, d.geometry_r, d.geometry_z, x, y, z);
      ix += e * x; iy += e * y; iz += e * z; impact_weight += e;
    }
  }
  if (members.empty() || se <= 0.) return false;
  energy = se + gauss2(state).first * sigma_energy(se, d);
  if (!(energy > 0.) || !std::isfinite(energy)) return false;
  if (d.ecal_min_significance > 0. &&
      !(energy > d.ecal_min_significance * sigma_energy(energy, d)))
    return false;
  if (!(energy > d.threshold) || !std::isfinite(energy)) return false;
  double n = std::sqrt(sx * sx + sy * sy + sz * sz);
  double dx = sx / n, dy = sy / n, dz = sz / n;
  const double ang = d.ang_a >= 0. ? 1e-3 * std::sqrt(d.ang_a * d.ang_a / se + d.ang_b * d.ang_b / (se * se) +
                                                      d.ang_c * d.ang_c)
                                   : d.angular;
  bool card_smeared = false;
  if (d.angular_model != 0 && impact_weight > 0.) {
    const double pt_true = std::hypot(sx, sy);
    const double eta_true = std::asinh(sz / pt_true);
    const double eta_tower = (std::floor(eta_true / d.merge_size) + 0.5) * d.merge_size;
    double sigma_theta = 0., sigma_phi = 0.;
    card_angular_sigma(d, eta_tower, energy, sigma_theta, sigma_phi);
    if (sigma_theta > 0. && sigma_phi > 0.) {
      const double theta0 = std::atan2(std::hypot(ix, iy), iz);
      const double phi0 = std::atan2(iy, ix);
      const auto g = gauss2(state);
      const double theta = std::min(std::max(theta0 + g.first * sigma_theta, 1e-6),
                                    M_PI - 1e-6);
      double phi = phi0 + g.second * sigma_phi;
      phi = std::atan2(std::sin(phi), std::cos(phi));
      dx = std::sin(theta) * std::cos(phi);
      dy = std::sin(theta) * std::sin(phi);
      dz = std::cos(theta);
      card_smeared = true;
    }
  }
  if (card_smeared) {
    // direction already set from the card angular model
  } else if (d.merge_mode == 0 && ang < 0.) {
    // Delphes tower: a uniformly random point inside the cluster's eta-phi bin.
    const double pt = std::hypot(sx, sy);
    const double eta = (std::floor(std::asinh(sz / pt) / d.merge_size) +
                        PhotonSmearing::uniform01(state)) * d.merge_size;
    const double phi = (std::floor(std::atan2(sy, sx) / d.merge_size) +
                        PhotonSmearing::uniform01(state)) * d.merge_size;
    const double th = 2. * std::atan(std::exp(-eta));
    dx = std::sin(th) * std::cos(phi); dy = std::sin(th) * std::sin(phi); dz = std::cos(th);
  } else if (ang > 0.) {
    double ux = -dy, uy = dx, uz = 0.;
    double un = std::hypot(ux, uy);
    if (un < 1e-9) { ux = 1.; uy = 0.; un = 1.; }
    ux /= un; uy /= un;
    const double vx = dy * uz - dz * uy, vy = dz * ux - dx * uz,
                 vz = dx * uy - dy * ux;
    const auto g = gauss2(state);
    dx += ang * (g.first * ux + g.second * vx);
    dy += ang * (g.first * uy + g.second * vy);
    dz += ang * (g.first * uz + g.second * vz);
    n = std::sqrt(dx * dx + dy * dy + dz * dz);
    dx /= n; dy /= n; dz /= n;
  }
  // Delphes PR226 pointing: smear the true flight direction, with delta
  // measured between energy-weighted flight and impact vectors.
  if (pointing && d.pointing_model > 0 && impact_weight > 0. && se > 0.) {
    const double flight_norm = std::sqrt(sx * sx + sy * sy + sz * sz);
    const double impact_norm = std::sqrt(ix * ix + iy * iy + iz * iz);
    if (flight_norm > 0. && impact_norm > 0.) {
      double cos_delta = (sx * ix + sy * iy + sz * iz) /
                         (flight_norm * impact_norm);
      cos_delta = std::min(1.0, std::max(-1.0, cos_delta));
      const double delta = std::acos(cos_delta);
      const double pt_true = std::hypot(sx, sy);
      const double eta_true = pt_true > 0. ? std::asinh(sz / pt_true) : 0.;
      const double eta_formula = d.merge_mode == 0
          ? (std::floor(eta_true / d.merge_size) + 0.5) * d.merge_size
          : eta_true;
      double sigma_theta_p = 0., sigma_phi_p = 0.;
      card_pointing_sigma(d, eta_formula, energy, delta, sigma_theta_p,
                          sigma_phi_p);
      if (sigma_theta_p > 0. && sigma_phi_p > 0.) {
        const auto g = gauss2(state);
        const double theta_flight = std::atan2(pt_true, sz);
        const double phi_flight = std::atan2(sy, sx);
        double theta_p = theta_flight + g.first * sigma_theta_p;
        theta_p = std::min(std::max(theta_p, 1e-6), M_PI - 1e-6);
        double phi_p = phi_flight + g.second * sigma_phi_p;
        phi_p = std::atan2(std::sin(phi_p), std::cos(phi_p));
        pointing->valid = true;
        pointing->theta = theta_p;
        pointing->phi = phi_p;
        pointing->sigma_theta = sigma_theta_p;
        pointing->sigma_phi = sigma_phi_p;
        pointing->hit_x = ix / impact_weight;
        pointing->hit_y = iy / impact_weight;
        pointing->hit_z = iz / impact_weight;
      }
    }
  }
  px = dx * energy; py = dy * energy; pz = dz * energy;
  return true;
}

inline Cluster rebuild(int ridx, const std::vector<std::vector<int>>& links,
                       const RVec<edm4hep::MCParticleData>& mc,
                       const RVec<int>& parent_indices,
                       const RVec<int>& daughter_indices,
                       uint64_t event_entry, const Design& d) {
  Cluster out;
  if (ridx < 0 || (size_t)ridx >= links.size()) return out;
  std::vector<int> linked;
  for (int m : links[ridx])
    if (mc[m].PDG == 22 && mc[m].generatorStatus == 1) linked.push_back(m);
  if (linked.empty()) return out;
  std::vector<int> pool = linked;
  for (int m : linked) {
    for (unsigned k = mc[m].parents_begin; k < mc[m].parents_end; ++k) {
      if (k >= parent_indices.size()) break;
      const int p = parent_indices[k];
      if (p < 0 || (size_t)p >= mc.size()) continue;
      const int apdg = std::abs(mc[p].PDG);
      if (apdg != 111 && apdg != 221) continue;
      for (unsigned j = mc[p].daughters_begin; j < mc[p].daughters_end; ++j) {
        if (j >= daughter_indices.size()) break;
        const int s = daughter_indices[j];
        if (s >= 0 && (size_t)s < mc.size() && mc[s].PDG == 22 &&
            mc[s].generatorStatus == 1 &&
            std::find(pool.begin(), pool.end(), s) == pool.end())
          pool.push_back(s);
      }
    }
  }
  const int seed = *std::max_element(linked.begin(), linked.end(), [&](int a, int b) {
    return energy_of(mc[a]) < energy_of(mc[b]);
  });
  std::vector<int> cluster, rest;
  for (int m : pool) (m == seed || merged(mc[seed], mc[m], d) ? cluster : rest).push_back(m);
  uint64_t state = seed_for(event_entry, ridx, d.tag);
  out.n_photons = (int)cluster.size();
  out.ok = smear_cluster(cluster, mc, state, d, out.px, out.py, out.pz, out.energy);
  out.partner_ok = smear_cluster(rest, mc, state, d, out.partner_px, out.partner_py,
                                 out.partner_pz, out.partner_energy);
  return out;
}

inline Design make_design(double stochastic, double constant, double electronics,
                          double angular, int merge_mode, double merge_size,
                          double threshold, uint64_t tag) {
  return Design{stochastic, constant, electronics, angular, merge_mode, merge_size, threshold, tag};
}

// Per-candidate outputs for one design, shared by all decay chains.
struct Result {
  RVec<float> mass;          // candidate mass with the emulated neutral(s); -999 if lost
  RVec<float> neutral_energy;
  RVec<int> n_merged;        // MC photons in the (first) candidate neutral cluster
  RVec<float> veto_mass;     // m(candidate neutral, its resolved sibling); -1 if none
};

inline float inv_mass(double px, double py, double pz, double e) {
  const double m2 = e * e - px * px - py * py - pz * pz;
  return m2 > 0. ? (float)std::sqrt(m2) : (m2 > -1e-6 ? 0.f : -999.f);
}

// Generic: candidate = charged system (cpx..ce, per candidate) + 1 or 2 neutrals.
inline Result emulate(const RVec<double>& cpx, const RVec<double>& cpy,
                      const RVec<double>& cpz, const RVec<double>& ce,
                      const RVec<int>& neutral1, const RVec<int>& neutral2,
                      size_t n_reco, const RVec<edm4hep::MCParticleData>& mc,
                      const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,
                      const RVec<int>& parent_indices, const RVec<int>& daughter_indices,
                      uint64_t event_entry, const Design& d) {
  const auto links = links_by_reco(n_reco, assoc_reco, assoc_mc, mc.size());
  Result out;
  const size_t n = neutral1.size();
  out.mass.reserve(n); out.neutral_energy.reserve(n); out.n_merged.reserve(n); out.veto_mass.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    const Cluster c1 = rebuild(neutral1[i], links, mc, parent_indices, daughter_indices, event_entry, d);
    out.n_merged.push_back(c1.n_photons);
    out.neutral_energy.push_back(c1.ok ? (float)c1.energy : -999.f);
    out.veto_mass.push_back(c1.ok && c1.partner_ok
        ? inv_mass(c1.px + c1.partner_px, c1.py + c1.partner_py, c1.pz + c1.partner_pz,
                   c1.energy + c1.partner_energy) : -1.f);
    if (!c1.ok) { out.mass.push_back(-999.f); continue; }
    double px = cpx[i] + c1.px, py = cpy[i] + c1.py, pz = cpz[i] + c1.pz, e = ce[i] + c1.energy;
    if (i < neutral2.size() && neutral2[i] >= 0) {
      Design d2 = d; d2.tag = d.tag ^ 0x5A5AULL;
      const Cluster c2 = rebuild(neutral2[i], links, mc, parent_indices, daughter_indices,
                                 event_entry, d2);
      if (!c2.ok) { out.mass.push_back(-999.f); continue; }
      px += c2.px; py += c2.py; pz += c2.pz; e += c2.energy;
    }
    out.mass.push_back(inv_mass(px, py, pz, e));
  }
  return out;
}

// Lambda_b -> Lambda gamma (direct photon, or eta -> gamma gamma neutral).
inline Result emulate_lb(const LbCandidateBuilder::Result& c, size_t n_reco,
                         const RVec<edm4hep::MCParticleData>& mc,
                         const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,
                         const RVec<int>& parent_indices, const RVec<int>& daughter_indices,
                         uint64_t event_entry, double stochastic, double constant,
                         double electronics, double angular, int merge_mode,
                         double merge_size, double threshold, unsigned long long tag) {
  RVec<double> px, py, pz, e;
  RVec<int> n1, n2;
  for (size_t i = 0; i < c.lb_mass.size(); ++i) {
    const int s = c.lb_lambda_slot[i];
    px.push_back(c.lambda_px[s]); py.push_back(c.lambda_py[s]);
    pz.push_back(c.lambda_pz[s]); e.push_back(c.lambda_energy[s]);
    n1.push_back(c.lb_photon_index[i]); n2.push_back(c.lb_photon2_index[i]);
  }
  return emulate(px, py, pz, e, n1, n2, n_reco, mc, assoc_reco, assoc_mc, parent_indices,
                 daughter_indices, event_entry,
                 make_design(stochastic, constant, electronics, angular, merge_mode,
                             merge_size, threshold, tag));
}

// B(s) -> mu+ mu- gamma.
inline Result emulate_mumu(const BsMuMuGammaBuilder::Result& c, size_t n_reco,
                           const RVec<edm4hep::MCParticleData>& mc,
                           const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,
                           const RVec<int>& parent_indices, const RVec<int>& daughter_indices,
                           uint64_t event_entry, double stochastic, double constant,
                           double electronics, double angular, int merge_mode,
                           double merge_size, double threshold, unsigned long long tag) {
  RVec<double> px, py, pz, e;
  RVec<int> n1, n2;
  for (size_t i = 0; i < c.bs_mass.size(); ++i) {
    const int s = c.bs_dimuon_slot[i];
    px.push_back(c.dimuon_px[s]); py.push_back(c.dimuon_py[s]);
    pz.push_back(c.dimuon_pz[s]); e.push_back(c.dimuon_energy[s]);
    n1.push_back(c.bs_photon_index[i]); n2.push_back(-1);
  }
  return emulate(px, py, pz, e, n1, n2, n_reco, mc, assoc_reco, assoc_mc, parent_indices,
                 daughter_indices, event_entry,
                 make_design(stochastic, constant, electronics, angular, merge_mode,
                             merge_size, threshold, tag));
}

// B(s) -> gamma gamma (each "photon" may be an emulated merged pi0/eta).
inline Result emulate_gg(const B2GammaGammaBuilder::Result& c, size_t n_reco,
                         const RVec<edm4hep::MCParticleData>& mc,
                         const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,
                         const RVec<int>& parent_indices, const RVec<int>& daughter_indices,
                         uint64_t event_entry, double stochastic, double constant,
                         double electronics, double angular, int merge_mode,
                         double merge_size, double threshold, unsigned long long tag) {
  const size_t n = c.gg_mass.size();
  RVec<double> zero(n, 0.);
  RVec<int> n1(c.gg_photon1_index.begin(), c.gg_photon1_index.end()),
            n2(c.gg_photon2_index.begin(), c.gg_photon2_index.end());
  return emulate(zero, zero, zero, zero, n1, n2, n_reco, mc, assoc_reco, assoc_mc,
                 parent_indices, daughter_indices, event_entry,
                 make_design(stochastic, constant, electronics, angular, merge_mode,
                             merge_size, threshold, tag));
}

// Overloads with the energy-dependent direction term (ang_a, ang_b, ang_c in mrad).
inline Design with_angular_formula(Design d, double a, double b, double c) {
  d.ang_a = a; d.ang_b = b; d.ang_c = c;
  return d;
}

#define CALO_EMULATION_ANG_OVERLOAD(NAME, RESULT_T, CANDS)                                          \
  inline Result NAME(const RESULT_T& c, size_t n_reco, const RVec<edm4hep::MCParticleData>& mc,     \
                     const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,                         \
                     const RVec<int>& parent_indices, const RVec<int>& daughter_indices,             \
                     uint64_t event_entry, double stochastic, double constant, double electronics,   \
                     double angular, int merge_mode, double merge_size, double threshold,            \
                     unsigned long long tag, double ang_a, double ang_b, double ang_c) {             \
    return NAME##_design(c, n_reco, mc, assoc_reco, assoc_mc, parent_indices, daughter_indices,      \
                         event_entry, with_angular_formula(make_design(stochastic, constant,         \
                         electronics, angular, merge_mode, merge_size, threshold, tag),              \
                         ang_a, ang_b, ang_c));                                                      \
  }

inline Result emulate_lb_design(const LbCandidateBuilder::Result& c, size_t n_reco,
                                const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& assoc_reco,
                                const RVec<int>& assoc_mc, const RVec<int>& parent_indices,
                                const RVec<int>& daughter_indices, uint64_t event_entry, const Design& d) {
  RVec<double> px, py, pz, e;
  RVec<int> n1, n2;
  for (size_t i = 0; i < c.lb_mass.size(); ++i) {
    const int s = c.lb_lambda_slot[i];
    px.push_back(c.lambda_px[s]); py.push_back(c.lambda_py[s]);
    pz.push_back(c.lambda_pz[s]); e.push_back(c.lambda_energy[s]);
    n1.push_back(c.lb_photon_index[i]); n2.push_back(c.lb_photon2_index[i]);
  }
  return emulate(px, py, pz, e, n1, n2, n_reco, mc, assoc_reco, assoc_mc, parent_indices,
                 daughter_indices, event_entry, d);
}

inline Result emulate_mumu_design(const BsMuMuGammaBuilder::Result& c, size_t n_reco,
                                  const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& assoc_reco,
                                  const RVec<int>& assoc_mc, const RVec<int>& parent_indices,
                                  const RVec<int>& daughter_indices, uint64_t event_entry, const Design& d) {
  RVec<double> px, py, pz, e;
  RVec<int> n1, n2;
  for (size_t i = 0; i < c.bs_mass.size(); ++i) {
    const int s = c.bs_dimuon_slot[i];
    px.push_back(c.dimuon_px[s]); py.push_back(c.dimuon_py[s]);
    pz.push_back(c.dimuon_pz[s]); e.push_back(c.dimuon_energy[s]);
    n1.push_back(c.bs_photon_index[i]); n2.push_back(-1);
  }
  return emulate(px, py, pz, e, n1, n2, n_reco, mc, assoc_reco, assoc_mc, parent_indices,
                 daughter_indices, event_entry, d);
}

inline Result emulate_gg_design(const B2GammaGammaBuilder::Result& c, size_t n_reco,
                                const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& assoc_reco,
                                const RVec<int>& assoc_mc, const RVec<int>& parent_indices,
                                const RVec<int>& daughter_indices, uint64_t event_entry, const Design& d) {
  const size_t n = c.gg_mass.size();
  RVec<double> zero(n, 0.);
  RVec<int> n1(c.gg_photon1_index.begin(), c.gg_photon1_index.end()),
            n2(c.gg_photon2_index.begin(), c.gg_photon2_index.end());
  return emulate(zero, zero, zero, zero, n1, n2, n_reco, mc, assoc_reco, assoc_mc,
                 parent_indices, daughter_indices, event_entry, d);
}

CALO_EMULATION_ANG_OVERLOAD(emulate_lb, LbCandidateBuilder::Result, lb)
CALO_EMULATION_ANG_OVERLOAD(emulate_mumu, BsMuMuGammaBuilder::Result, bs)
CALO_EMULATION_ANG_OVERLOAD(emulate_gg, B2GammaGammaBuilder::Result, gg)

}  // namespace FCCAnalyses::CaloEmulation

#endif
