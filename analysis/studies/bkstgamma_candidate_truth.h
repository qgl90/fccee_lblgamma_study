// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Truth labels for B0 / Bs -> K*0(-> K pi) gamma builder output. Labels only,
// downstream of candidate building (same contract as bs_candidate_truth.h).
//   bk_truth_matched       the two tracks come from one K*0 (|PDG| 313) whose
//                          parent is the configured b meson, and the photon's
//                          parent is that b meson (either mass assignment)
//   bk_hypothesis_correct  the track taken as the kaon is the MC kaon (|PDG| 321)
#ifndef BKSTGAMMA_STUDIES_BKSTGAMMA_CANDIDATE_TRUTH_H
#define BKSTGAMMA_STUDIES_BKSTGAMMA_CANDIDATE_TRUTH_H

// resonance_pdg_abs / second_track_pdg_abs: 313 / 211 for K*0 -> K pi (default), 333 / 321 for phi -> K+ K-.

#include <algorithm>
#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "bkstgamma_candidate_builder.h"
#include "bs_candidate_truth.h"

namespace FCCAnalyses::BKstGammaTruth {

using ROOT::VecOps::RVec;
using FCCAnalyses::BsMuMuGammaTruth::parents;

struct Labels {
  std::vector<int> reco_mc_index, reco_mc_pdg, reco_mc_parent_index, reco_mc_parent_pdg;
  std::vector<int> bk_truth_matched, bk_hypothesis_correct, bk_mc_index, bk_mc_pdg;
  int n_truth_matched_bk = 0;
};

inline Labels label(const BKstGammaBuilder::Result& candidates,
                    const RVec<edm4hep::ReconstructedParticleData>& reco,
                    const RVec<edm4hep::MCParticleData>& mc,
                    const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,
                    const RVec<int>& parent_indices, int parent_pdg_abs,
                    int resonance_pdg_abs = 313, int second_track_pdg_abs = 211) {
  Labels out;
  std::vector<int> reco_links(reco.size(), 0), mc_links(mc.size(), 0), associated(reco.size(), -1);
  const size_t n = std::min(assoc_reco.size(), assoc_mc.size());
  for (size_t j = 0; j < n; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (r < 0 || m < 0 || (size_t)r >= reco.size() || (size_t)m >= mc.size()) continue;
    ++reco_links[r]; ++mc_links[m]; associated[r] = m;
  }
  for (size_t r = 0; r < reco.size(); ++r) {
    const int m = associated[r];
    const bool unique = reco_links[r] == 1 && m >= 0 && mc_links[m] == 1 && mc[m].generatorStatus == 1;
    out.reco_mc_index.push_back(unique ? m : -1);
    out.reco_mc_pdg.push_back(unique ? mc[m].PDG : 0);
    const auto pp = unique ? parents(m, mc, parent_indices) : std::vector<int>{};
    out.reco_mc_parent_index.push_back(pp.empty() ? -1 : pp.front());
    out.reco_mc_parent_pdg.push_back(pp.empty() ? 0 : mc[pp.front()].PDG);
  }
  for (size_t i = 0; i < candidates.bk_mass.size(); ++i) {
    const int k = out.reco_mc_index[candidates.bk_kaon_index[i]];
    const int p = out.reco_mc_index[candidates.bk_pion_index[i]];
    const int g = out.reco_mc_index[candidates.bk_photon_index[i]];
    out.bk_hypothesis_correct.push_back(k >= 0 && std::abs(mc[k].PDG) == 321 &&
                                        p >= 0 && std::abs(mc[p].PDG) == second_track_pdg_abs ? 1 : 0);
    int b = -1;
    const int kp = out.reco_mc_parent_index[candidates.bk_kaon_index[i]];
    const int pp = out.reco_mc_parent_index[candidates.bk_pion_index[i]];
    if (k >= 0 && p >= 0 && g >= 0 && kp >= 0 && kp == pp && std::abs(mc[kp].PDG) == resonance_pdg_abs &&
        mc[g].PDG == 22) {
      for (int kb : parents(kp, mc, parent_indices)) {
        if (std::abs(mc[kb].PDG) != parent_pdg_abs) continue;
        for (int gb : parents(g, mc, parent_indices)) if (gb == kb) b = kb;
      }
    }
    out.bk_truth_matched.push_back(b >= 0 ? 1 : 0);
    out.bk_mc_index.push_back(b);
    out.bk_mc_pdg.push_back(b >= 0 ? mc[b].PDG : 0);
    if (b >= 0) ++out.n_truth_matched_bk;
  }
  return out;
}

}  // namespace FCCAnalyses::BKstGammaTruth

#endif
