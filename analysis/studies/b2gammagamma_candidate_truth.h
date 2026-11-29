// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Truth labels for Bs -> gamma gamma builder output. Only labels
// candidates; never removes or changes them. Parent sharing is checked
// against a configurable b-meson PDG (531 default, 511 for the B0 twin),
// and the reco-level ancestry table (reco_mc_parent_pdg etc.) gives the
// pi0/eta ancestry needed by the merged-pi0 background studies.
#ifndef B2GAMGAM_STUDIES_B2GAMGAM_CANDIDATE_TRUTH_H
#define B2GAMGAM_STUDIES_B2GAMGAM_CANDIDATE_TRUTH_H

#include <algorithm>
#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "b2gammagamma_candidate_builder.h"

namespace FCCAnalyses::B2GammaGammaTruth {

using ROOT::VecOps::RVec;
using FCCAnalyses::B2GammaGammaBuilder::Result;

struct Labels {
  std::vector<int> reco_mc_index, reco_mc_pdg, reco_mc_n_parents;
  std::vector<int> reco_mc_parent_index, reco_mc_parent_pdg;
  std::vector<int> reco_mc_grandparent_index, reco_mc_grandparent_pdg;
  std::vector<int> gg_truth_matched, gg_mc_index, gg_mc_pdg;
  // Per-photon chain diagnosis: which of the two photons is matched and
  // each photon's parent PDG (111 = pi0, 221 = eta, 5xx = B meson).
  std::vector<int> gg_photon1_matched, gg_photon2_matched;
  std::vector<int> gg_photon1_parent_pdg, gg_photon2_parent_pdg;
  int n_truth_matched_gg = 0;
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
    out.reco_mc_n_parents.push_back(static_cast<int>(pp.size()));
    out.reco_mc_parent_index.push_back(parent);
    out.reco_mc_parent_pdg.push_back(parent >= 0 ? mc[parent].PDG : 0);
    out.reco_mc_grandparent_index.push_back(grandparent);
    out.reco_mc_grandparent_pdg.push_back(
        grandparent >= 0 ? mc[grandparent].PDG : 0);
  }

  for (size_t i = 0; i < candidates.gg_mass.size(); ++i) {
    const int r1 = candidates.gg_photon1_index[i];
    const int r2 = candidates.gg_photon2_index[i];
    const int g1 = out.reco_mc_index[r1];
    const int g2 = out.reco_mc_index[r2];
    const auto pp1 = g1 >= 0 ? parents(g1, mc, parent_indices) :
                               std::vector<int>{};
    const auto pp2 = g2 >= 0 ? parents(g2, mc, parent_indices) :
                               std::vector<int>{};
    out.gg_photon1_matched.push_back(
        g1 >= 0 && mc[g1].PDG == 22 ? 1 : 0);
    out.gg_photon2_matched.push_back(
        g2 >= 0 && mc[g2].PDG == 22 ? 1 : 0);
    const int p1 = pp1.empty() ? -1 : pp1.front();
    const int p2 = pp2.empty() ? -1 : pp2.front();
    out.gg_photon1_parent_pdg.push_back(p1 >= 0 ? mc[p1].PDG : 0);
    out.gg_photon2_parent_pdg.push_back(p2 >= 0 ? mc[p2].PDG : 0);
    int parent = -1;
    if (p1 >= 0 && p1 == p2 && std::abs(mc[p1].PDG) == parent_pdg_abs)
      parent = p1;
    out.gg_truth_matched.push_back(parent >= 0 ? 1 : 0);
    out.gg_mc_index.push_back(parent);
    out.gg_mc_pdg.push_back(parent >= 0 ? mc[parent].PDG : 0);
    if (parent >= 0) ++out.n_truth_matched_gg;
  }
  return out;
}

}  // namespace FCCAnalyses::B2GammaGammaTruth

#endif
