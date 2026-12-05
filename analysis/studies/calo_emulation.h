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
};

struct Cluster {
  double px = 0., py = 0., pz = 0., energy = 0.;
  int n_photons = 0;        // MC photons merged into the candidate cluster
  bool ok = false;
  double partner_px = 0., partner_py = 0., partner_pz = 0., partner_energy = 0.;
  bool partner_ok = false;  // resolved sibling cluster above threshold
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
inline void impact(const edm4hep::MCParticleData& p, double& x, double& y,
                   double& z) {
  constexpr double kR = 2250., kZ = 2500.;
  const double vx = p.vertex.x, vy = p.vertex.y, vz = p.vertex.z;
  const double e = energy_of(p);
  const double ux = p.momentum.x / e, uy = p.momentum.y / e,
               uz = p.momentum.z / e;
  // barrel: |v + t u|_T = R
  const double a = ux * ux + uy * uy, b = 2. * (vx * ux + vy * uy),
               c = vx * vx + vy * vy - kR * kR;
  double t = a > 1e-12 ? (-b + std::sqrt(std::max(b * b - 4. * a * c, 0.))) / (2. * a)
                       : 1e12;
  if (std::abs(vz + t * uz) > kZ) t = ((uz > 0 ? kZ : -kZ) - vz) / uz;
  x = vx + t * ux; y = vy + t * uy; z = vz + t * uz;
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
  impact(seed, x1, y1, z1); impact(other, x2, y2, z2);
  return std::sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2) +
                   (z1 - z2) * (z1 - z2)) < d.merge_size;
}

// Smear a set of MC photons as one cluster; false if empty or below threshold.
inline bool smear_cluster(const std::vector<int>& members,
                          const RVec<edm4hep::MCParticleData>& mc,
                          uint64_t& state, const Design& d, double& px,
                          double& py, double& pz, double& energy) {
  double sx = 0., sy = 0., sz = 0., se = 0.;
  for (int m : members) {
    sx += mc[m].momentum.x; sy += mc[m].momentum.y; sz += mc[m].momentum.z;
    se += energy_of(mc[m]);
  }
  if (members.empty() || se <= 0.) return false;
  const double rel = std::sqrt(d.stochastic * d.stochastic / se +
                               d.constant * d.constant +
                               d.electronics * d.electronics / (se * se));
  energy = se * (1. + gauss2(state).first * rel);
  if (!(energy > d.threshold) || !std::isfinite(energy)) return false;
  double n = std::sqrt(sx * sx + sy * sy + sz * sz);
  double dx = sx / n, dy = sy / n, dz = sz / n;
  const double ang = d.ang_a >= 0. ? 1e-3 * std::sqrt(d.ang_a * d.ang_a / se + d.ang_b * d.ang_b / (se * se) +
                                                      d.ang_c * d.ang_c)
                                   : d.angular;
  if (d.merge_mode == 0 && ang < 0.) {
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
