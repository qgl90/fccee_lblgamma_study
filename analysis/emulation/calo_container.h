// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Whole-event calorimeter emulation: "same event, other ECAL".
//
// All photons of an EDM4hep event are removed and rebuilt from its final-state MC photons with one design
// (calo_response.h); every other reconstructed object is copied unchanged. The result replaces
// ReconstructedParticles, Photon#0.index, Electron#0.index and MCRecoAssociations for everything downstream, so
// candidates, isolation, event shape and truth labels all see the emulated calorimeter.
//
//   1. pool     final-state MC photons inside eta_max
//   2. cluster  in descending true energy, a photon joins the cluster of its tower (merge_mode tower) or the nearest
//               cluster seed within merge_size mm at the ECAL face (distance); otherwise it starts a cluster
//   3. measure  each cluster once: energy, direction, optional pointing
//   4. select   photon list = clusters passing threshold and efficiency. Clusters failing them stay in the particle
//               collection as type 22, as in the Delphes cards.
//
// Not emulated (as in the input sample): tracks, vertices, field, material, PID, electrons, neutral hadrons, and
// overlaps of photons with hadron showers. It is not a regenerated Delphes sample.
#ifndef RADIATIVE_B_CALO_CONTAINER_H
#define RADIATIVE_B_CALO_CONTAINER_H

#include <map>

#include "calo_response.h"
#include "edm4hep/ReconstructedParticleData.h"

namespace FCCAnalyses::CaloContainer {

using ROOT::VecOps::RVec;
using CaloResponse::Design;
using edm4hep::MCParticleData;
using edm4hep::ReconstructedParticleData;

struct Event {
  RVec<ReconstructedParticleData> particles;
  RVec<int> selected_photons, electrons, assoc_reco, assoc_mc;
  RVec<int> new_index;  // input index -> rebuilt index, -1 for the removed photons
  // aligned with particles; -999 / 0 = no pointing measurement
  RVec<float> pointing_theta, pointing_phi, pointing_sigma_theta, pointing_sigma_phi;
  RVec<float> pointing_hit_x, pointing_hit_y, pointing_hit_z;
  RVec<int> pointing_valid;
  int n_reco_photons = 0, n_unmatched_reco_photons = 0, n_input_selected = 0;
  int n_mc_photons = 0, n_clusters = 0, n_merged = 0, n_selected = 0;
  int n_electrons = 0, n_electrons_dropped = 0;

  void add(const ReconstructedParticleData& p, const CaloResponse::Pointing& q) {
    const auto f = [&](double v) { return q.valid ? static_cast<float>(v) : -999.f; };
    particles.push_back(p);
    pointing_theta.push_back(f(q.theta)); pointing_phi.push_back(f(q.phi));
    pointing_sigma_theta.push_back(f(q.sigma_theta)); pointing_sigma_phi.push_back(f(q.sigma_phi));
    pointing_hit_x.push_back(f(q.hit.x)); pointing_hit_y.push_back(f(q.hit.y)); pointing_hit_z.push_back(f(q.hit.z));
    pointing_valid.push_back(q.valid ? 1 : 0);
  }
};

inline bool valid(int i, size_t n) { return i >= 0 && static_cast<size_t>(i) < n; }

struct Cluster {
  std::vector<int> members;  // members[0] = seed
  CaloResponse::Vec3 seed_hit;
  CaloResponse::Measured measured;
};

// Step 2. `pool` must be sorted by descending energy.
inline std::vector<Cluster> make_clusters(const std::vector<int>& pool, const RVec<MCParticleData>& mc,
                                          const Design& d) {
  std::vector<Cluster> clusters;
  std::map<std::pair<long, long>, size_t> tower;
  for (int m : pool) {
    Cluster c;
    if (d.merge_mode == 0) {
      const auto [it, is_new] = tower.try_emplace(
          CaloResponse::tower_of(CaloResponse::reference_vector(mc[m], d), d), clusters.size());
      if (!is_new) { clusters[it->second].members.push_back(m); continue; }
    } else {
      c.seed_hit = CaloResponse::impact(mc[m], d.geometry_r, d.geometry_z);
      double best = d.merge_size;
      Cluster* nearest = nullptr;
      for (auto& o : clusters) {
        const double r = CaloResponse::norm({o.seed_hit.x - c.seed_hit.x, o.seed_hit.y - c.seed_hit.y,
                                             o.seed_hit.z - c.seed_hit.z});
        if (r < best) { best = r; nearest = &o; }
      }
      if (nearest) { nearest->members.push_back(m); continue; }
    }
    c.members.push_back(m);
    clusters.push_back(c);
  }
  return clusters;
}

inline Event rebuild(const RVec<ReconstructedParticleData>& reco, const RVec<MCParticleData>& mc,
                     const RVec<int>& assoc_reco, const RVec<int>& assoc_mc, const RVec<int>& selected_photons,
                     const RVec<int>& electrons, const RVec<int>& parents, const RVec<int>& daughters,
                     uint64_t event_entry, const Design& d) {
  Event out;
  const size_t n_reco = reco.size(), n_mc = mc.size(), n_assoc = std::min(assoc_reco.size(), assoc_mc.size());

  // Input photons: Delphes type 22, plus anything in the selected photon list.
  std::vector<char> is_photon(n_reco, 0), matched(n_reco, 0);
  for (size_t r = 0; r < n_reco; ++r) is_photon[r] = reco[r].type == 22;
  for (int r : selected_photons)
    if (valid(r, n_reco)) { is_photon[r] = 1; ++out.n_input_selected; }

  // Step 1.
  std::vector<char> in_pool(n_mc, 0);
  std::vector<int> pool;
  const auto is_final_photon = [&](int m) { return mc[m].PDG == 22 && mc[m].generatorStatus == 1; };
  const auto add_to_pool = [&](int m) {
    if (!valid(m, n_mc) || in_pool[m] || !is_final_photon(m) || !(CaloResponse::energy_of(mc[m]) > 0.)) return;
    if (d.direction_reference == 1 && !CaloResponse::starts_inside(mc[m], d)) return;
    const double eta = CaloResponse::eta_of(CaloResponse::reference_vector(mc[m], d));
    if (!std::isfinite(eta) || std::abs(eta) > d.eta_max) return;
    in_pool[m] = 1;
    pool.push_back(m);
  };
  for (size_t j = 0; j < n_assoc; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (!valid(r, n_reco) || !valid(m, n_mc) || !is_photon[r] || !is_final_photon(m)) continue;
    matched[r] = 1;
    if (d.truth_pool == 0) add_to_pool(m);
  }
  for (size_t r = 0; r < n_reco; ++r) {
    out.n_reco_photons += is_photon[r];
    out.n_unmatched_reco_photons += is_photon[r] && !matched[r];
  }
  if (d.truth_pool == 1) {
    for (size_t m = 0; m < n_mc; ++m) add_to_pool(static_cast<int>(m));
  } else {
    const std::vector<int> linked = pool;
    for (int m : linked)
      for (unsigned k = mc[m].parents_begin; k < mc[m].parents_end && k < parents.size(); ++k) {
        const int p = parents[k];
        if (!valid(p, n_mc) || (std::abs(mc[p].PDG) != 111 && std::abs(mc[p].PDG) != 221)) continue;
        for (unsigned j = mc[p].daughters_begin; j < mc[p].daughters_end && j < daughters.size(); ++j)
          add_to_pool(daughters[j]);
      }
  }
  out.n_mc_photons = static_cast<int>(pool.size());
  std::sort(pool.begin(), pool.end(), [&](int a, int b) {
    const double ea = CaloResponse::energy_of(mc[a]), eb = CaloResponse::energy_of(mc[b]);
    return ea != eb ? ea > eb : a < b;
  });

  // Steps 2 and 3.
  auto clusters = make_clusters(pool, mc, d);
  const uint64_t key = d.content_seed ? CaloResponse::event_key(mc) : event_entry;
  for (auto& c : clusters)
    c.measured = CaloResponse::measure(c.members, mc, CaloResponse::seed_for(key, c.members[0], d.tag), d);
  clusters.erase(std::remove_if(clusters.begin(), clusters.end(), [](const Cluster& c) { return !c.measured.ok; }),
                 clusters.end());
  std::sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b) {
    return a.measured.energy != b.measured.energy ? a.measured.energy > b.measured.energy : a.members[0] < b.members[0];
  });
  out.n_clusters = static_cast<int>(clusters.size());

  // Everything that is not a photon, unchanged, with its truth links.
  auto& new_index = out.new_index;
  new_index.assign(n_reco, -1);
  for (size_t r = 0; r < n_reco; ++r) {
    if (is_photon[r]) continue;
    new_index[r] = static_cast<int>(out.particles.size());
    out.add(reco[r], {});
  }
  for (size_t j = 0; j < n_assoc; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (!valid(r, n_reco) || !valid(m, n_mc) || new_index[r] < 0) continue;
    out.assoc_reco.push_back(new_index[r]);
    out.assoc_mc.push_back(m);
  }
  for (int r : electrons) {
    if (!valid(r, n_reco)) continue;
    if (new_index[r] >= 0) out.electrons.push_back(new_index[r]);
    else ++out.n_electrons_dropped;
  }
  out.n_electrons = static_cast<int>(out.electrons.size());

  // Delphes marks "no track" by a track range past the end of the track list. Index 0 would hand the first track of the
  // event to every photon in code that only checks tracks_begin < size, such as the flavour-tagging inputs.
  unsigned no_track = 0;
  for (const auto& p : reco) no_track = std::max<unsigned>(no_track, p.tracks_end);

  // The rebuilt photons, and step 4.
  for (const auto& c : clusters) {
    const auto& q = c.measured;
    const int index = static_cast<int>(out.particles.size());
    ReconstructedParticleData p{};
    p.type = 22;
    p.tracks_begin = p.tracks_end = no_track;
    p.energy = static_cast<float>(q.energy);
    p.momentum.x = static_cast<float>(q.momentum.x);
    p.momentum.y = static_cast<float>(q.momentum.y);
    p.momentum.z = static_cast<float>(q.momentum.z);
    out.add(p, q.pointing);
    out.n_merged += c.members.size() > 1;
    for (int m : c.members) { out.assoc_reco.push_back(index); out.assoc_mc.push_back(m); }
    if (q.energy < d.threshold || q.energy > d.energy_max) continue;
    uint64_t state = CaloResponse::seed_for(key, c.members[0], d.tag ^ 0xEFF1ULL);
    if (d.efficiency < 1. && CaloResponse::uniform01(state) > d.efficiency) continue;
    out.selected_photons.push_back(index);
  }
  out.n_selected = static_cast<int>(out.selected_photons.size());
  return out;
}

// Links of a copied collection (e.g. Muon#0.index) in the rebuilt event.
inline RVec<int> remap(const RVec<int>& input, const RVec<int>& new_index) {
  RVec<int> out;
  for (int i : input)
    if (valid(i, new_index.size()) && new_index[i] >= 0) out.push_back(new_index[i]);
  return out;
}

inline RVec<int> photons_above(const RVec<ReconstructedParticleData>& p, double energy) {
  RVec<int> out;
  for (size_t i = 0; i < p.size(); ++i)
    if (p[i].type == 22 && p[i].energy > energy) out.push_back(static_cast<int>(i));
  return out;
}
inline RVec<float> photon_energy(const RVec<ReconstructedParticleData>& p, const RVec<int>& index) {
  return ROOT::VecOps::Map(index, [&](int i) { return p[i].energy; });
}
inline RVec<float> photon_theta(const RVec<ReconstructedParticleData>& p, const RVec<int>& index) {
  return ROOT::VecOps::Map(index, [&](int i) {
    return static_cast<float>(std::atan2(std::hypot(p[i].momentum.x, p[i].momentum.y), p[i].momentum.z)); });
}
inline RVec<float> photon_phi(const RVec<ReconstructedParticleData>& p, const RVec<int>& index) {
  return ROOT::VecOps::Map(index, [&](int i) {
    return static_cast<float>(std::atan2(p[i].momentum.y, p[i].momentum.x)); });
}

}  // namespace FCCAnalyses::CaloContainer

#endif
