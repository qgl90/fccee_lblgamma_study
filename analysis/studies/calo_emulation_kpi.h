// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Calorimeter-design emulation wrapper for B(s) -> K*0(-> K pi) gamma: the
// candidate photon of bkstgamma_candidate_builder.h is rebuilt per design with
// calo_emulation.h, the K pi system is kept as measured (same as emulate_mumu).
#ifndef BKSTGAMMA_STUDIES_CALO_EMULATION_KPI_H
#define BKSTGAMMA_STUDIES_CALO_EMULATION_KPI_H

#include "calo_emulation.h"
#include "bkstgamma_candidate_builder.h"

namespace FCCAnalyses::CaloEmulation {

// B(s) -> K*0(-> K pi) gamma.
inline Result emulate_kpi(const BKstGammaBuilder::Result& c, size_t n_reco,
                          const RVec<edm4hep::MCParticleData>& mc,
                          const RVec<int>& assoc_reco, const RVec<int>& assoc_mc,
                          const RVec<int>& parent_indices, const RVec<int>& daughter_indices,
                          uint64_t event_entry, double stochastic, double constant,
                          double electronics, double angular, int merge_mode,
                          double merge_size, double threshold, unsigned long long tag) {
  RVec<double> px, py, pz, e;
  RVec<int> n1, n2;
  for (size_t i = 0; i < c.bk_mass.size(); ++i) {
    const int s = c.bk_kst_slot[i];
    px.push_back(c.kst_px[s]); py.push_back(c.kst_py[s]);
    pz.push_back(c.kst_pz[s]); e.push_back(c.kst_energy[s]);
    n1.push_back(c.bk_photon_index[i]); n2.push_back(-1);
  }
  return emulate(px, py, pz, e, n1, n2, n_reco, mc, assoc_reco, assoc_mc, parent_indices,
                 daughter_indices, event_entry,
                 make_design(stochastic, constant, electronics, angular, merge_mode,
                             merge_size, threshold, tag));
}

inline Result emulate_kpi_design(const BKstGammaBuilder::Result& c, size_t n_reco,
                                 const RVec<edm4hep::MCParticleData>& mc, const RVec<int>& assoc_reco,
                                 const RVec<int>& assoc_mc, const RVec<int>& parent_indices,
                                 const RVec<int>& daughter_indices, uint64_t event_entry, const Design& d) {
  RVec<double> px, py, pz, e;
  RVec<int> n1, n2;
  for (size_t i = 0; i < c.bk_mass.size(); ++i) {
    const int s = c.bk_kst_slot[i];
    px.push_back(c.kst_px[s]); py.push_back(c.kst_py[s]);
    pz.push_back(c.kst_pz[s]); e.push_back(c.kst_energy[s]);
    n1.push_back(c.bk_photon_index[i]); n2.push_back(-1);
  }
  return emulate(px, py, pz, e, n1, n2, n_reco, mc, assoc_reco, assoc_mc, parent_indices,
                 daughter_indices, event_entry, d);
}

CALO_EMULATION_ANG_OVERLOAD(emulate_kpi, BKstGammaBuilder::Result, bk)

}  // namespace FCCAnalyses::CaloEmulation

#endif
