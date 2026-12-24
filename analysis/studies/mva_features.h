// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Candidate-level MVA features shared by the B(s) -> mu mu gamma, B -> K*0 gamma
// and B(s) -> gamma gamma Stage-1 chains, following the Lambda_b v5 BDT inputs
// (lb_candidate_observables.h): isolation in a Delta R(eta, phi) cone around the
// photon(s) and around the charged system, Z-closure Delta E / |Delta p| from the
// candidate plus the rest of the event in the opposite thrust hemisphere, and
// pointing of the B momentum to its displacement. Candidate daughters (their reco
// indices) never enter their own isolation or the rest of the event. Features are
// computed blind of truth. Missing quantities (no vertex, no charged system) are
// written as kMissing = -999.
#ifndef RADIATIVE_B_MVA_FEATURES_H
#define RADIATIVE_B_MVA_FEATURES_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/ReconstructedParticleData.h"

namespace FCCAnalyses::MVAFeatures {

using ROOT::VecOps::RVec;
constexpr float kMissing = -999.f;

struct P4 { double px = 0., py = 0., pz = 0., e = 0.; };

inline double eta_of(double px, double py, double pz) {
  const double pt = std::hypot(px, py);
  return pt > 0. ? std::asinh(pz / pt) : std::numeric_limits<double>::quiet_NaN();
}
inline double delta_r(double px1, double py1, double pz1, double px2, double py2, double pz2) {
  const double e1 = eta_of(px1, py1, pz1), e2 = eta_of(px2, py2, pz2);
  if (!std::isfinite(e1) || !std::isfinite(e2)) return std::numeric_limits<double>::infinity();
  const double dphi = std::remainder(std::atan2(py1, px1) - std::atan2(py2, px2), 2. * M_PI);
  return std::hypot(e1 - e2, dphi);
}

// Element i of v at slot[i] (slot-indexed candidate arrays, e.g. dimuon or K* slots).
inline RVec<float> take(const std::vector<float>& v, const std::vector<int>& slot) {
  RVec<float> out; out.reserve(slot.size());
  for (int s : slot) out.push_back(s >= 0 && (size_t)s < v.size() ? v[s] : kMissing);
  return out;
}

struct Result {
  RVec<float> b_eta, b_p, gamma1_eta, gamma2_eta, pointing_cos;
  RVec<float> iso_g1_all_e, iso_g2_all_e, iso_c_charged_e;
  RVec<int> iso_g1_all_n, iso_g2_all_n, iso_c_charged_n;
  RVec<float> delta_e, delta_p;
  RVec<int> n_same_hemi, n_opp_hemi;
};

// Per candidate i: B four-momentum (bpx..be), up to three member reco indices
// (m1, m2, m3; -1 if unused), photon reco indices g1, g2 (-1 if unused) as the
// photon isolation centres, charged-system momentum (cpx, cpy, cpz; zero if none)
// as the charged isolation centre, decay vertex (svx..; kMissing if none) and the
// primary vertex (pvx, pvy, pvz) for the pointing angle.
// thrust = Algorithms::calculate_thrust output {value, x, y, z}.
inline Result compute(const RVec<edm4hep::ReconstructedParticleData>& particles,
                      const RVec<float>& thrust,
                      const RVec<float>& bpx, const RVec<float>& bpy, const RVec<float>& bpz, const RVec<float>& be,
                      const RVec<int>& m1, const RVec<int>& m2, const RVec<int>& m3,
                      const RVec<int>& g1, const RVec<int>& g2,
                      const RVec<float>& cpx, const RVec<float>& cpy, const RVec<float>& cpz,
                      const RVec<float>& svx, const RVec<float>& svy, const RVec<float>& svz,
                      double pvx, double pvy, double pvz, double cone, double ecm) {
  Result out;
  const double tx = thrust.size() >= 4 ? thrust[1] : 0., ty = thrust.size() >= 4 ? thrust[2] : 0.,
               tz = thrust.size() >= 4 ? thrust[3] : 1.;
  const size_t n = bpx.size();
  for (size_t i = 0; i < n; ++i) {
    const int mem[3] = {i < m1.size() ? m1[i] : -1, i < m2.size() ? m2[i] : -1, i < m3.size() ? m3[i] : -1};
    auto is_member = [&](int j) { return j == mem[0] || j == mem[1] || j == mem[2]; };
    const double bp = std::sqrt(double(bpx[i]) * bpx[i] + double(bpy[i]) * bpy[i] + double(bpz[i]) * bpz[i]);
    out.b_p.push_back(bp);
    const double beta = eta_of(bpx[i], bpy[i], bpz[i]);
    out.b_eta.push_back(std::isfinite(beta) ? beta : kMissing);
    auto photon_dir = [&](int gi, double& x, double& y, double& z) {
      if (gi < 0 || (size_t)gi >= particles.size()) return false;
      x = particles[gi].momentum.x; y = particles[gi].momentum.y; z = particles[gi].momentum.z; return true;
    };
    double g1x = 0, g1y = 0, g1z = 0, g2x = 0, g2y = 0, g2z = 0;
    const bool has_g1 = photon_dir(i < g1.size() ? g1[i] : -1, g1x, g1y, g1z);
    const bool has_g2 = photon_dir(i < g2.size() ? g2[i] : -1, g2x, g2y, g2z);
    const double e1 = has_g1 ? eta_of(g1x, g1y, g1z) : NAN, e2 = has_g2 ? eta_of(g2x, g2y, g2z) : NAN;
    out.gamma1_eta.push_back(std::isfinite(e1) ? e1 : kMissing);
    out.gamma2_eta.push_back(std::isfinite(e2) ? e2 : kMissing);
    const bool has_c = i < cpx.size() && (cpx[i] != 0.f || cpy[i] != 0.f || cpz[i] != 0.f);
    // pointing: cos(B momentum, SV - PV)
    if (i < svx.size() && svx[i] != kMissing && std::isfinite(svx[i]) && bp > 0.) {
      const double dx = svx[i] - pvx, dy = svy[i] - pvy, dz = svz[i] - pvz;
      const double dn = std::sqrt(dx * dx + dy * dy + dz * dz);
      out.pointing_cos.push_back(dn > 0. ? (bpx[i] * dx + bpy[i] * dy + bpz[i] * dz) / (bp * dn) : kMissing);
    } else {
      out.pointing_cos.push_back(kMissing);
    }
    const double side = bpx[i] * tx + bpy[i] * ty + bpz[i] * tz;  // candidate hemisphere
    double ig1e = 0., ig2e = 0., ice = 0.; int ig1n = 0, ig2n = 0, icn = 0, nsame = 0, nopp = 0;
    P4 opp;
    for (size_t j = 0; j < particles.size(); ++j) {
      if (is_member((int)j)) continue;
      const auto& q = particles[j];
      const double qx = q.momentum.x, qy = q.momentum.y, qz = q.momentum.z, qe = q.energy;
      if (!std::isfinite(qx) || !std::isfinite(qy) || !std::isfinite(qz) || !std::isfinite(qe)) continue;
      const double qs = qx * tx + qy * ty + qz * tz;
      if (side * qs >= 0.) {
        ++nsame;
        if (has_g1 && delta_r(g1x, g1y, g1z, qx, qy, qz) < cone) { ig1e += qe; ++ig1n; }
        if (has_g2 && delta_r(g2x, g2y, g2z, qx, qy, qz) < cone) { ig2e += qe; ++ig2n; }
        if (has_c && q.charge != 0.f && delta_r(cpx[i], cpy[i], cpz[i], qx, qy, qz) < cone) { ice += qe; ++icn; }
      } else {
        ++nopp; opp.px += qx; opp.py += qy; opp.pz += qz; opp.e += qe;
      }
    }
    out.iso_g1_all_e.push_back(has_g1 ? ig1e : kMissing); out.iso_g1_all_n.push_back(has_g1 ? ig1n : -1);
    out.iso_g2_all_e.push_back(has_g2 ? ig2e : kMissing); out.iso_g2_all_n.push_back(has_g2 ? ig2n : -1);
    out.iso_c_charged_e.push_back(has_c ? ice : kMissing); out.iso_c_charged_n.push_back(has_c ? icn : -1);
    // Z closure: candidate + opposite-hemisphere rest of event against (0, 0, 0, ecm).
    const double dxp = bpx[i] + opp.px, dyp = bpy[i] + opp.py, dzp = bpz[i] + opp.pz;
    out.delta_e.push_back(be[i] + opp.e - ecm);
    out.delta_p.push_back(std::sqrt(dxp * dxp + dyp * dyp + dzp * dzp));
    out.n_same_hemi.push_back(nsame); out.n_opp_hemi.push_back(nopp);
  }
  return out;
}

}  // namespace FCCAnalyses::MVAFeatures

#endif
