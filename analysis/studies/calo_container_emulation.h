// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Truth-based event-container emulation for calorimeter scenarios.
//
// Unlike calo_emulation.h (which rebuilds a single candidate neutral), this
// header rebuilds the complete ECAL neutral collection of an EDM4hep event
// from its final-state MC photons.  The returned container is a drop-in
// ReconstructedParticles replacement for the downstream candidate builder:
// non-photon objects (charged tracks, neutral hadrons, ...) are copied
// unchanged, all photon entries are removed and regenerated from truth,
// and new MCRecoAssociations pairs are returned alongside the collection.
//
// Photon pool:
//   * by default, every final-state MC photon inside the design acceptance;
//   * with truth_pool = 0 (legacy closure mode), only final-state MC photons
//     linked to an input reco photon (type 22 or in the selected photon list)
//     plus final-state photon siblings of a linked pi0/eta parent.
// The all-truth mode is required when the input card has a higher photon
// threshold than the emulated design (e.g. 2 GeV central Z->bb input versus
// ALFA/GRAiNITA at 0.2 GeV), and when sub-threshold truth photons can merge
// into a reconstructed cluster.
// The input calorimeter card is not modified.  One event can produce one
// duplicate collection per named design; the deterministic seed is
// (event_entry, seed MC photon, design tag), so runs are repeatable and
// different designs are statistically independent.
//
// Not modelled here: tracking/vertexing, material conversions, neutral
// hadron response, shower overlaps with unrelated particles, and detector
// reconstruction inefficiencies.  Those remain those of the input sample.
#ifndef RADIATIVE_B_CALO_CONTAINER_EMULATION_H
#define RADIATIVE_B_CALO_CONTAINER_EMULATION_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <utility>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "calo_emulation.h"

namespace FCCAnalyses::CaloContainerEmulation {

using ROOT::VecOps::RVec;
using edm4hep::MCParticleData;
using edm4hep::ReconstructedParticleData;

struct EmulatedEvent {
  RVec<ReconstructedParticleData> particles;
  RVec<int> selected_photons;
  RVec<int> electrons;
  RVec<int> assoc_reco;
  RVec<int> assoc_mc;
  // Pointing fields aligned with `particles` (indexed by the same particle
  // index).  -999/0 means no pointing measurement for that object.
  RVec<float> pointing_theta, pointing_phi;
  RVec<float> pointing_sigma_theta, pointing_sigma_phi;
  RVec<float> pointing_hit_x, pointing_hit_y, pointing_hit_z;
  RVec<int> pointing_valid;

  int n_reco_photons = 0;
  int n_unmatched_reco_photons = 0;
  int n_mc_photons = 0;
  int n_clusters = 0;
  int n_selected = 0;
  int n_merged = 0;
  int n_input_selected = 0;
  int n_electrons = 0;
  int n_electrons_dropped = 0;
};

inline double eta_of(const MCParticleData& p) {
  const double pt = std::hypot(double(p.momentum.x), double(p.momentum.y));
  return pt > 0. ? std::asinh(double(p.momentum.z) / pt)
                 : std::numeric_limits<double>::quiet_NaN();
}

inline double phi_of(const MCParticleData& p) {
  return std::atan2(double(p.momentum.y), double(p.momentum.x));
}

inline bool valid_index(int i, size_t n) {
  return i >= 0 && static_cast<size_t>(i) < n;
}

// Rebuild the complete ReconstructedParticles collection for one design.
//
// `selected_photons` is the original selected-photon index list (used as a
// diagnostic and to identify selected photon entries even if a caller has a
// non-standard type code).  The returned `selected_photons` indexes the new
// `particles` vector and contains clusters above the design threshold.
inline EmulatedEvent rebuild(
    const RVec<ReconstructedParticleData>& reco,
    const RVec<MCParticleData>& mc,
    const RVec<int>& assoc_reco,
    const RVec<int>& assoc_mc,
    const RVec<int>& selected_photons,
    const RVec<int>& input_electrons,
    const RVec<int>& parent_indices,
    const RVec<int>& daughter_indices,
    uint64_t event_entry,
    double stochastic, double constant, double electronics,
    double angular, int merge_mode, double merge_size,
    double threshold, unsigned long long tag,
    double ang_a, double ang_b, double ang_c,
    double eta_max,
    double energy_max, double ecal_min_significance, double efficiency,
    int angular_model, double geometry_r, double geometry_z,
    int pointing_model = 0, int truth_pool = 1) {
  EmulatedEvent out;

  const size_t n_reco = reco.size();
  const size_t n_mc = mc.size();
  const size_t n_assoc = std::min(assoc_reco.size(), assoc_mc.size());

  // Original reco -> MC links.
  std::vector<std::vector<int>> links(n_reco);
  for (size_t j = 0; j < n_assoc; ++j) {
    const int r = assoc_reco[j];
    const int m = assoc_mc[j];
    if (valid_index(r, n_reco) && valid_index(m, n_mc))
      links[static_cast<size_t>(r)].push_back(m);
  }

  // Photon records in the input container.  Type 22 is the Delphes/EDM4hep
  // photon code; selected indices are included as a defensive union.
  std::vector<char> is_photon(n_reco, 0);
  for (size_t r = 0; r < n_reco; ++r)
    if (reco[r].type == 22) is_photon[r] = 1;
  for (int r : selected_photons)
    if (valid_index(r, n_reco)) {
      is_photon[static_cast<size_t>(r)] = 1;
      ++out.n_input_selected;
    }
  for (size_t r = 0; r < n_reco; ++r)
    if (is_photon[r]) ++out.n_reco_photons;

  // Collect the truth photon pool: photons linked to a reco photon, plus
  // final-state photon daughters of a linked photon's pi0/eta parent.
  std::vector<char> in_pool(n_mc, 0);
  std::vector<int> pool;
  auto add_to_pool = [&](int m) {
    if (!valid_index(m, n_mc) || in_pool[static_cast<size_t>(m)]) return;
    const auto& p = mc[static_cast<size_t>(m)];
    if (p.PDG != 22 || p.generatorStatus != 1) return;
    const double eta = eta_of(p);
    if (!std::isfinite(eta) || std::abs(eta) > eta_max) return;
    in_pool[static_cast<size_t>(m)] = 1;
    pool.push_back(m);
  };

  for (size_t r = 0; r < n_reco; ++r) {
    if (!is_photon[r]) continue;
    bool matched = false;
    for (int m : links[r]) {
      if (!valid_index(m, n_mc)) continue;
      const auto& p = mc[static_cast<size_t>(m)];
      if (p.PDG == 22 && p.generatorStatus == 1) {
        matched = true;
        if (truth_pool == 0) add_to_pool(m);
      }
    }
    if (!matched) ++out.n_unmatched_reco_photons;
  }

  if (truth_pool != 0) {
    // Rebuild from all final-state truth photons in acceptance.  This
    // recovers photons below the input card threshold and photons without an
    // input reco link, and lets every truth photon participate in merging.
    for (size_t m = 0; m < n_mc; ++m) add_to_pool(static_cast<int>(m));
  } else {
    // Legacy card-closure pool: linked photons plus their pi0/eta siblings.
    const size_t n_linked_pool = pool.size();
    for (size_t ip = 0; ip < n_linked_pool; ++ip) {
      const int m = pool[ip];
      if (!valid_index(m, n_mc)) continue;
      const auto& daughter = mc[static_cast<size_t>(m)];
      for (unsigned k = daughter.parents_begin; k < daughter.parents_end; ++k) {
        if (k >= parent_indices.size()) break;
        const int pindex = parent_indices[k];
        if (!valid_index(pindex, n_mc)) continue;
        const auto& parent = mc[static_cast<size_t>(pindex)];
        if (std::abs(parent.PDG) != 111 && std::abs(parent.PDG) != 221) continue;
        for (unsigned j = parent.daughters_begin; j < parent.daughters_end; ++j) {
          if (j >= daughter_indices.size()) break;
          add_to_pool(daughter_indices[j]);
        }
      }
    }
  }
  out.n_mc_photons = static_cast<int>(pool.size());

  // Deterministic descending-energy seed order.  Same energy -> lower MC
  // index first; never rely on sort stability across implementations.
  std::sort(pool.begin(), pool.end(), [&](int a, int b) {
    const auto ea = CaloEmulation::energy_of(mc[static_cast<size_t>(a)]);
    const auto eb = CaloEmulation::energy_of(mc[static_cast<size_t>(b)]);
    return ea != eb ? ea > eb : a < b;
  });

  struct TruthCluster {
    std::vector<int> members;
    int seed_mc = -1;
    double impact_x = 0., impact_y = 0., impact_z = 0.;
    bool has_impact = false;
    double energy = 0., px = 0., py = 0., pz = 0.;
    CaloEmulation::Pointing pointing;
  };
  std::vector<TruthCluster> clusters;
  std::map<std::pair<long, long>, int> tower_bin;

  for (int m : pool) {
    const auto& p = mc[static_cast<size_t>(m)];
    if (clusters.empty()) {
      TruthCluster c;
      c.seed_mc = m;
      c.members.push_back(m);
      if (merge_mode == 0) {
        const double eta = eta_of(p), phi = phi_of(p);
        tower_bin[{static_cast<long>(std::floor(eta / merge_size)),
                   static_cast<long>(std::floor(phi / merge_size))}] =
            static_cast<int>(clusters.size());
      } else {
        CaloEmulation::impact(p, geometry_r, geometry_z, c.impact_x, c.impact_y, c.impact_z);
        c.has_impact = true;
      }
      clusters.push_back(c);
      continue;
    }
    if (merge_mode == 0) {
      const double eta = eta_of(p), phi = phi_of(p);
      const std::pair<long, long> key{
          static_cast<long>(std::floor(eta / merge_size)),
          static_cast<long>(std::floor(phi / merge_size))};
      const auto it = tower_bin.find(key);
      if (it != tower_bin.end()) {
        clusters[static_cast<size_t>(it->second)].members.push_back(m);
        continue;
      }
      TruthCluster c;
      c.seed_mc = m;
      c.members.push_back(m);
      tower_bin[key] = static_cast<int>(clusters.size());
      clusters.push_back(c);
    } else {
      double x, y, z;
      CaloEmulation::impact(p, geometry_r, geometry_z, x, y, z);
      int best = -1;
      double best_d2 = std::numeric_limits<double>::infinity();
      for (size_t ic = 0; ic < clusters.size(); ++ic) {
        if (!clusters[ic].has_impact) continue;
        const double dx = clusters[ic].impact_x - x;
        const double dy = clusters[ic].impact_y - y;
        const double dz = clusters[ic].impact_z - z;
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best_d2) {
          best_d2 = d2;
          best = static_cast<int>(ic);
        }
      }
      if (best >= 0 && std::sqrt(best_d2) < merge_size) {
        clusters[static_cast<size_t>(best)].members.push_back(m);
        continue;
      }
      TruthCluster c;
      c.seed_mc = m;
      c.members.push_back(m);
      c.impact_x = x;
      c.impact_y = y;
      c.impact_z = z;
      c.has_impact = true;
      clusters.push_back(c);
    }
  }

  // Smear each truth cluster once.  threshold=0 keeps low-energy clusters in
  // the container; the design threshold is applied to selected_photons.
  CaloEmulation::Design d = CaloEmulation::make_design(
      stochastic, constant, electronics, angular, merge_mode, merge_size,
      0.0, tag);
  d.ang_a = ang_a;
  d.ang_b = ang_b;
  d.ang_c = ang_c;
  d.energy_max = energy_max;
  d.ecal_min_significance = ecal_min_significance;
  d.efficiency = efficiency;
  d.angular_model = angular_model;
  d.geometry_r = geometry_r;
  d.geometry_z = geometry_z;
  d.pointing_model = pointing_model;
  for (auto& c : clusters) {
    c.energy = 0.;
    c.px = c.py = c.pz = 0.;
    uint64_t state = PhotonSmearing::seed_for(event_entry, c.seed_mc, tag);
    double px = 0., py = 0., pz = 0., energy = 0.;
    if (!CaloEmulation::smear_cluster(c.members, mc, state, d, px, py, pz,
                                      energy, &c.pointing))
      continue;
    if (!(energy > 0.) || !std::isfinite(energy)) continue;
    c.px = px;
    c.py = py;
    c.pz = pz;
    c.energy = energy;
  }
  clusters.erase(
      std::remove_if(clusters.begin(), clusters.end(), [](const auto& c) {
        return !(c.energy > 0.) || !std::isfinite(c.energy);
      }),
      clusters.end());
  std::sort(clusters.begin(), clusters.end(), [](const auto& a, const auto& b) {
    return a.energy != b.energy ? a.energy > b.energy : a.seed_mc < b.seed_mc;
  });
  out.n_clusters = static_cast<int>(clusters.size());

  // Copy non-photon reconstructed particles unchanged and remap their
  // association pairs.
  std::vector<int> old_to_new(n_reco, -1);
  for (size_t r = 0; r < n_reco; ++r) {
    if (is_photon[r]) continue;
    old_to_new[r] = static_cast<int>(out.particles.size());
    out.particles.push_back(reco[r]);
    out.pointing_theta.push_back(-999.f);
    out.pointing_phi.push_back(-999.f);
    out.pointing_sigma_theta.push_back(-999.f);
    out.pointing_sigma_phi.push_back(-999.f);
    out.pointing_hit_x.push_back(-999.f);
    out.pointing_hit_y.push_back(-999.f);
    out.pointing_hit_z.push_back(-999.f);
    out.pointing_valid.push_back(0);
  }
  for (size_t j = 0; j < n_assoc; ++j) {
    const int r = assoc_reco[j];
    const int m = assoc_mc[j];
    if (!valid_index(r, n_reco) || !valid_index(m, n_mc)) continue;
    const int nr = old_to_new[static_cast<size_t>(r)];
    if (nr < 0) continue;  // replaced photon: use the rebuilt cluster links
    out.assoc_reco.push_back(nr);
    out.assoc_mc.push_back(m);
  }

  // Electron objects are preserved card outputs (tracks); only their indices
  // need remapping because replaced photons were removed from the collection.
  // Their four-momenta and the card's electron response are not re-smeared.
  for (int r : input_electrons) {
    if (!valid_index(r, n_reco)) continue;
    const int nr = old_to_new[static_cast<size_t>(r)];
    if (nr >= 0) out.electrons.push_back(nr);
    else ++out.n_electrons_dropped;
  }
  out.n_electrons = static_cast<int>(out.electrons.size());

  // Append rebuilt photon clusters and their truth links.
  for (const auto& c : clusters) {
    if (static_cast<int>(c.members.size()) > 1) ++out.n_merged;
    ReconstructedParticleData p;
    p.type = 22;
    p.energy = static_cast<float>(c.energy);
    p.momentum.x = static_cast<float>(c.px);
    p.momentum.y = static_cast<float>(c.py);
    p.momentum.z = static_cast<float>(c.pz);
    p.mass = 0.f;
    p.charge = 0.f;
    const int new_index = static_cast<int>(out.particles.size());
    out.particles.push_back(p);
    const auto& pt = c.pointing;
    out.pointing_theta.push_back(static_cast<float>(pt.valid ? pt.theta : -999.));
    out.pointing_phi.push_back(static_cast<float>(pt.valid ? pt.phi : -999.));
    out.pointing_sigma_theta.push_back(static_cast<float>(pt.valid ? pt.sigma_theta : -999.));
    out.pointing_sigma_phi.push_back(static_cast<float>(pt.valid ? pt.sigma_phi : -999.));
    out.pointing_hit_x.push_back(static_cast<float>(pt.valid ? pt.hit_x : -999.));
    out.pointing_hit_y.push_back(static_cast<float>(pt.valid ? pt.hit_y : -999.));
    out.pointing_hit_z.push_back(static_cast<float>(pt.valid ? pt.hit_z : -999.));
    out.pointing_valid.push_back(pt.valid ? 1 : 0);
    for (int m : c.members) {
      if (!valid_index(m, n_mc)) continue;
      out.assoc_reco.push_back(new_index);
      out.assoc_mc.push_back(m);
    }
    if (c.energy >= threshold && c.energy <= energy_max) {
      bool pass = true;
      if (efficiency < 1.0) {
        uint64_t eff_state = PhotonSmearing::seed_for(event_entry, c.seed_mc, tag ^ 0xEFF1ULL);
        pass = PhotonSmearing::uniform01(eff_state) <= efficiency;
      }
      if (pass) out.selected_photons.push_back(new_index);
    }
  }
  out.n_selected = static_cast<int>(out.selected_photons.size());
  return out;
}

// Diagnostic response table for a photon collection.  Each row is one
// selected photon (or all photons when `all_particles` is true); `truth_*`
// is the sum of the linked final-state MC photons, so merged pi0/eta
// clusters and resolved siblings are compared against their truth cluster.
struct PhotonResponse {
  int n_particles = 0;
  int n_type22 = 0;
  RVec<int> particle_index, n_mc, mc_index;
  RVec<float> reco_energy, reco_eta, reco_phi;
  RVec<float> truth_energy, truth_eta, truth_phi;
};

inline float reco_eta_of(const ReconstructedParticleData& p) {
  const double pt = std::hypot(double(p.momentum.x), double(p.momentum.y));
  return pt > 0. ? static_cast<float>(
                       std::asinh(double(p.momentum.z) / pt))
                 : -999.f;
}

inline float reco_phi_of(const ReconstructedParticleData& p) {
  return static_cast<float>(
      std::atan2(double(p.momentum.y), double(p.momentum.x)));
}

inline PhotonResponse photon_response(
    const RVec<ReconstructedParticleData>& particles,
    const RVec<int>& selected_photons,
    const RVec<MCParticleData>& mc,
    const RVec<int>& assoc_reco,
    const RVec<int>& assoc_mc,
    bool all_particles) {
  PhotonResponse out;
  out.n_particles = static_cast<int>(particles.size());
  for (const auto& p : particles)
    if (p.type == 22) ++out.n_type22;

  std::vector<std::vector<int>> links(particles.size());
  const size_t n_assoc = std::min(assoc_reco.size(), assoc_mc.size());
  for (size_t j = 0; j < n_assoc; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (valid_index(r, particles.size()) && valid_index(m, mc.size()))
      links[static_cast<size_t>(r)].push_back(m);
  }

  auto add_index = [&](int r) {
    if (!valid_index(r, particles.size())) return;
    const auto& p = particles[static_cast<size_t>(r)];
    out.particle_index.push_back(r);
    out.reco_energy.push_back(p.energy);
    out.reco_eta.push_back(reco_eta_of(p));
    out.reco_phi.push_back(reco_phi_of(p));
    int leading = -1;
    double leading_e = -1.;
    double sx = 0., sy = 0., sz = 0., se = 0.;
    int n_mc = 0;
    for (int m : links[static_cast<size_t>(r)]) {
      const auto& q = mc[static_cast<size_t>(m)];
      if (q.PDG != 22 || q.generatorStatus != 1) continue;
      const double e = CaloEmulation::energy_of(q);
      ++n_mc;
      if (e > leading_e) {
        leading_e = e;
        leading = m;
      }
      sx += q.momentum.x;
      sy += q.momentum.y;
      sz += q.momentum.z;
      se += e;
    }
    out.n_mc.push_back(n_mc);
    out.mc_index.push_back(leading);
    if (n_mc == 0 || se <= 0.) {
      out.truth_energy.push_back(-999.f);
      out.truth_eta.push_back(-999.f);
      out.truth_phi.push_back(-999.f);
    } else {
      const double pt = std::hypot(sx, sy);
      out.truth_energy.push_back(static_cast<float>(se));
      out.truth_eta.push_back(
          pt > 0. ? static_cast<float>(std::asinh(sz / pt)) : -999.f);
      out.truth_phi.push_back(
          static_cast<float>(std::atan2(sy, sx)));
    }
  };

  if (all_particles) {
    for (int r = 0; r < static_cast<int>(particles.size()); ++r)
      add_index(r);
  } else {
    for (int r : selected_photons) add_index(r);
  }
  return out;
}

}  // namespace FCCAnalyses::CaloContainerEmulation

#endif
