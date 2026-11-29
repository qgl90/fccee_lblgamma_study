// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Truth labels for Bs -> mu+ mu- gamma builder output. This module only
// labels reconstructed candidates; it never removes or changes them, and it
// is only valid downstream of candidate building (same contract as
// lb_candidate_truth.h). All indices are slots of the original EDM4hep
// Particle or ReconstructedParticles collections within the event.
#ifndef BSMUMUGAMMA_STUDIES_BS_CANDIDATE_TRUTH_H
#define BSMUMUGAMMA_STUDIES_BS_CANDIDATE_TRUTH_H

#include <algorithm>
#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "bs_candidate_builder.h"

namespace FCCAnalyses::BsMuMuGammaTruth {

using ROOT::VecOps::RVec;
using FCCAnalyses::BsMuMuGammaBuilder::Result;

struct Labels {
  // Reco-level truth fields, one entry per ReconstructedParticles slot,
  // joined to a candidate through its muon/photon reco indices.
  std::vector<int> reco_mc_index, reco_mc_pdg, reco_mc_n_parents;
  std::vector<int> reco_mc_parent_index, reco_mc_parent_pdg;
  std::vector<int> reco_mc_grandparent_index, reco_mc_grandparent_pdg;
  std::vector<int> reco_mc_greatgrandparent_index,
      reco_mc_greatgrandparent_pdg;
  std::vector<float> reco_p, reco_energy, reco_mc_p, reco_mc_energy;
  std::vector<float> reco_mc_pt, reco_mc_eta, reco_mc_vertex_rxy;
  // The hypothesis flag tests daughter identity only (matched mu+, mu-).
  // Parent sharing with a real Bs0 is the stronger full match below.
  std::vector<int> dimuon_mass_hypothesis_correct;
  std::vector<int> dimuon_truth_matched, dimuon_bs_mc_index;
  std::vector<int> bs_mass_hypothesis_correct;
  std::vector<int> bs_truth_matched, bs_mc_index, bs_mc_pdg;
  int n_truth_matched_bs = 0;
};

inline std::vector<int> parents(int index,
                                const RVec<edm4hep::MCParticleData>& mc,
                                const RVec<int>& parent_indices) {
  std::vector<int> out;
  if (index < 0 || static_cast<size_t>(index) >= mc.size()) return out;
  const auto& particle = mc[index];
  for (unsigned j = particle.parents_begin; j < particle.parents_end; ++j) {
    if (j >= parent_indices.size()) continue;
    const int parent = parent_indices[j];
    if (parent >= 0 && static_cast<size_t>(parent) < mc.size())
      out.push_back(parent);
  }
  return out;
}

// Shared b-meson index (default Bs0, PDG configurable per sample for the
// B0 -> mu+ mu- gamma twin study) if both daughter MC particles list the
// same b meson as a parent; -1 otherwise.
inline int shared_bs(int first, int second,
                     const RVec<edm4hep::MCParticleData>& mc,
                     const RVec<int>& parent_indices, int parent_pdg_abs) {
  if (first < 0 || second < 0) return -1;
  for (int fparent : parents(first, mc, parent_indices)) {
    if (std::abs(mc[fparent].PDG) != parent_pdg_abs) continue;
    for (int sparent : parents(second, mc, parent_indices)) {
      if (fparent == sparent) return fparent;
    }
  }
  return -1;
}

inline Labels label(const Result& candidates,
                    const RVec<edm4hep::ReconstructedParticleData>& reco,
                    const RVec<edm4hep::MCParticleData>& mc,
                    const RVec<int>& assoc_reco,
                    const RVec<int>& assoc_mc,
                    const RVec<int>& parent_indices,
                    int parent_pdg_abs) {
  Labels out;
  std::vector<int> reco_links(reco.size(), 0), mc_links(mc.size(), 0);
  std::vector<int> associated_mc(reco.size(), -1);
  const size_t n = std::min(assoc_reco.size(), assoc_mc.size());
  for (size_t j = 0; j < n; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (r < 0 || m < 0 || static_cast<size_t>(r) >= reco.size() ||
        static_cast<size_t>(m) >= mc.size()) continue;
    ++reco_links[r];
    ++mc_links[m];
    associated_mc[r] = m;
  }

  for (size_t r = 0; r < reco.size(); ++r) {
    const int m = associated_mc[r];
    const bool unique = reco_links[r] == 1 && m >= 0 && mc_links[m] == 1 &&
                        mc[m].generatorStatus == 1;
    out.reco_mc_index.push_back(unique ? m : -1);
    out.reco_mc_pdg.push_back(unique ? mc[m].PDG : 0);
    const auto pp = unique ? parents(m, mc, parent_indices) :
                             std::vector<int>{};
    const int parent = pp.empty() ? -1 : pp.front();
    const auto gp = parent >= 0 ? parents(parent, mc, parent_indices) :
                                  std::vector<int>{};
    const int grandparent = gp.empty() ? -1 : gp.front();
    const auto ggp = grandparent >= 0 ?
        parents(grandparent, mc, parent_indices) : std::vector<int>{};
    const int greatgrandparent = ggp.empty() ? -1 : ggp.front();
    out.reco_mc_n_parents.push_back(static_cast<int>(pp.size()));
    out.reco_mc_parent_index.push_back(parent);
    out.reco_mc_parent_pdg.push_back(parent >= 0 ? mc[parent].PDG : 0);
    out.reco_mc_grandparent_index.push_back(grandparent);
    out.reco_mc_grandparent_pdg.push_back(
        grandparent >= 0 ? mc[grandparent].PDG : 0);
    out.reco_mc_greatgrandparent_index.push_back(greatgrandparent);
    out.reco_mc_greatgrandparent_pdg.push_back(
        greatgrandparent >= 0 ? mc[greatgrandparent].PDG : 0);
    const float px = unique ? mc[m].momentum.x : 0.f;
    const float py = unique ? mc[m].momentum.y : 0.f;
    const float pz = unique ? mc[m].momentum.z : 0.f;
    const float pt = std::hypot(px, py);
    const float mc_mag = std::hypot(pt, pz);
    const auto& rp = reco[r].momentum;
    out.reco_p.push_back(
        std::hypot(std::hypot(rp.x, rp.y), rp.z));
    out.reco_energy.push_back(reco[r].energy);
    out.reco_mc_p.push_back(unique ? mc_mag : -999.f);
    out.reco_mc_energy.push_back(unique ?
        std::sqrt(double(px) * px + double(py) * py + double(pz) * pz +
                  double(mc[m].mass) * mc[m].mass) : -999.f);
    out.reco_mc_pt.push_back(unique ? pt : -999.f);
    out.reco_mc_eta.push_back(unique && pt > 0.f ? std::asinh(pz / pt) :
                                                   -999.f);
    out.reco_mc_vertex_rxy.push_back(unique ?
        std::hypot(mc[m].vertex.x, mc[m].vertex.y) : -999.f);
  }

  for (size_t i = 0; i < candidates.dimuon_mass.size(); ++i) {
    const int mup = out.reco_mc_index[candidates.dimuon_muplus_index[i]];
    const int mum = out.reco_mc_index[candidates.dimuon_muminus_index[i]];
    // PDG convention: mu- is +13, mu+ is -13.
    const bool correct_hypothesis = mup >= 0 && mum >= 0 &&
        mc[mup].PDG == -13 && mc[mum].PDG == 13;
    out.dimuon_mass_hypothesis_correct.push_back(
        correct_hypothesis ? 1 : 0);
    const int bs = correct_hypothesis ?
        shared_bs(mup, mum, mc, parent_indices, parent_pdg_abs) : -1;
    out.dimuon_truth_matched.push_back(bs >= 0 ? 1 : 0);
    out.dimuon_bs_mc_index.push_back(bs);
  }

  for (size_t i = 0; i < candidates.bs_mass.size(); ++i) {
    const int slot = candidates.bs_dimuon_slot[i];
    out.bs_mass_hypothesis_correct.push_back(
        out.dimuon_mass_hypothesis_correct[slot]);
    const int dimuon_bs = out.dimuon_bs_mc_index[slot];
    const int photon = out.reco_mc_index[candidates.bs_photon_index[i]];
    int bs = -1;
    if (dimuon_bs >= 0 && photon >= 0 && mc[photon].PDG == 22) {
      for (int parent : parents(photon, mc, parent_indices)) {
        if (parent == dimuon_bs) { bs = parent; break; }
      }
    }
    out.bs_truth_matched.push_back(bs >= 0 ? 1 : 0);
    out.bs_mc_index.push_back(bs);
    out.bs_mc_pdg.push_back(bs >= 0 ? mc[bs].PDG : 0);
    if (bs >= 0) ++out.n_truth_matched_bs;
  }
  return out;
}

}  // namespace FCCAnalyses::BsMuMuGammaTruth

#endif
