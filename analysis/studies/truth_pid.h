// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Perfect charged-particle identification as a named, flagged scenario.
//
// IDEA Delphes provides no hadron identification, so the builders try every
// mass assignment. For the "perfect charged PID" scenario each candidate gets
// a flag, pid_ok, true when its charged tracks carry the species assigned to
// them, taken from the unique reco -> MC association (|PDG|; 0 when the track
// has no unique link). The flag is written next to the candidate and never
// used to build or select in Stage 1: the no-PID result uses all candidates,
// the perfect-PID result requires pid_ok offline. Neutrals (photons, merged
// pi0/eta) and the Lambda origin are labelled offline from the truth tables.
#ifndef RADIATIVE_B_TRUTH_PID_H
#define RADIATIVE_B_TRUTH_PID_H

#include <algorithm>
#include <cstdlib>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/MCParticleData.h"

namespace FCCAnalyses::TruthPID {

using ROOT::VecOps::RVec;

// |PDG| of the unique MC partner of each reco particle (0 if none or not unique).
inline RVec<int> reco_true_abs_pdg(size_t n_reco, const RVec<int>& assoc_reco,
                                   const RVec<int>& assoc_mc,
                                   const RVec<edm4hep::MCParticleData>& mc) {
  std::vector<int> links(n_reco, 0), partner(n_reco, -1);
  const size_t n = std::min(assoc_reco.size(), assoc_mc.size());
  for (size_t j = 0; j < n; ++j) {
    const int r = assoc_reco[j], m = assoc_mc[j];
    if (r < 0 || m < 0 || (size_t)r >= n_reco || (size_t)m >= mc.size()) continue;
    ++links[r]; partner[r] = m;
  }
  RVec<int> out(n_reco, 0);
  for (size_t r = 0; r < n_reco; ++r)
    if (links[r] == 1) out[r] = std::abs(mc[partner[r]].PDG);
  return out;
}

inline int pdg_at(const RVec<int>& pdg, int i) {
  return (i >= 0 && (size_t)i < pdg.size()) ? pdg[i] : 0;
}

// Per candidate: first track has |PDG| a and second |PDG| b.
template <class IndexVec>
RVec<int> pair_ok(const IndexVec& first, const IndexVec& second, const RVec<int>& pdg, int a, int b) {
  RVec<int> out(first.size(), 0);
  for (size_t i = 0; i < first.size() && i < second.size(); ++i)
    out[i] = (pdg_at(pdg, first[i]) == a && pdg_at(pdg, second[i]) == b) ? 1 : 0;
  return out;
}

}  // namespace FCCAnalyses::TruthPID

#endif
