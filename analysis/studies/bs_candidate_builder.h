// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Bs -> mu+ mu- gamma candidate builder for the v5-scale chain. Genuinely
// dimuon reconstruction, not a Lambda->p pi adaptation: muons come from the
// Delphes Muon collection (perfect identification assumption; a tunable
// pion->muon misidentification scenario must inject additional track indices
// upstream as a named scenario, not inside this builder).
//
// Candidates are built blind of truth. Truth labels are attached later by
// bs_candidate_truth.h. The vertex/impact-parameter machinery mirrors the
// Lambda_b builder (lb_candidate_builder.h) so response conventions
// (covariance layout, sentinels, mm units) stay identical across the two
// signal modes.
#ifndef BSMUMUGAMMA_STUDIES_BS_CANDIDATE_BUILDER_H
#define BSMUMUGAMMA_STUDIES_BS_CANDIDATE_BUILDER_H

#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "TVector3.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "edm4hep/TrackState.h"
#include "FCCAnalyses/VertexFitterSimple.h"
#include "FCCAnalyses/VertexingUtils.h"

namespace FCCAnalyses::BsMuMuGammaBuilder {

using ROOT::VecOps::RVec;

struct FourMomentum {
  double px = 0., py = 0., pz = 0., energy = 0.;
};

inline FourMomentum add(const FourMomentum& a, const FourMomentum& b) {
  return {a.px + b.px, a.py + b.py, a.pz + b.pz, a.energy + b.energy};
}

inline FourMomentum with_mass(const TVector3& momentum, double mass) {
  const double px = momentum.Px(), py = momentum.Py(), pz = momentum.Pz();
  return {px, py, pz,
          std::sqrt(px * px + py * py + pz * pz + mass * mass)};
}

inline float mass(const FourMomentum& p) {
  const double m2 = p.energy * p.energy - p.px * p.px -
                    p.py * p.py - p.pz * p.pz;
  return m2 > 0. ? static_cast<float>(std::sqrt(m2)) : -999.f;
}

// Event-level prerequisites, computed before any candidate fitting. The
// python driver filters on these counts so the snapshot keeps only events
// worth fitting; generated denominators come from Stage 0 and the cutflow.
struct InputCounts {
  int n_muons = 0, n_mu_plus = 0, n_mu_minus = 0;
  int n_photons = 0, has_pv = 0;
};

inline InputCounts inspect(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const VertexingUtils::FCCAnalysesVertex& pv,
    const RVec<int>& selected_muons,
    const RVec<int>& selected_photons) {
  InputCounts out;
  const auto& pos = pv.vertex.position;
  out.has_pv = pv.vertex.primary == 1 && pv.ntracks >= 2 &&
               std::isfinite(pos.x) && std::isfinite(pos.y) &&
               std::isfinite(pos.z) ? 1 : 0;
  for (int index : selected_muons) {
    if (index < 0 || static_cast<size_t>(index) >= particles.size()) continue;
    ++out.n_muons;
    if (particles[index].charge > 0) ++out.n_mu_plus;
    if (particles[index].charge < 0) ++out.n_mu_minus;
  }
  for (int index : selected_photons) {
    if (index >= 0 && static_cast<size_t>(index) < particles.size())
      ++out.n_photons;
  }
  return out;
}

struct Result {
  int n_muon_pairs = 0;
  int n_pairs_nonprimary = 0;
  int n_vertex_fits = 0;
  int n_dimuons_fit_valid = 0;
  int n_dimuons_fit_good = 0;
  int n_dimuons = 0;
  int n_bs_before_mass_window = 0;
  int n_bs_before_hemisphere = 0;
  int n_bs = 0;
  int pv_valid = 0, n_pv_tracks = 0;
  float pv_x = -999.f, pv_y = -999.f, pv_z = -999.f;
  float thrust_value = -999.f, thrust_x = -999.f;
  float thrust_y = -999.f, thrust_z = -999.f;

  // Dimuon slots: one per accepted fitted mu+ mu- vertex. Indices refer to
  // the original ReconstructedParticles collection; muplus carries positive
  // charge by construction.
  std::vector<int> dimuon_muplus_index, dimuon_muminus_index;
  std::vector<int> dimuon_nonprimary;
  std::vector<float> dimuon_mass, dimuon_pt;
  std::vector<float> dimuon_px, dimuon_py, dimuon_pz, dimuon_energy;
  std::vector<float> dimuon_muplus_px, dimuon_muplus_py, dimuon_muplus_pz,
                     dimuon_muplus_energy;
  std::vector<float> dimuon_muminus_px, dimuon_muminus_py, dimuon_muminus_pz,
                     dimuon_muminus_energy;
  std::vector<float> dimuon_muplus_d0, dimuon_muminus_d0;
  std::vector<float> dimuon_muplus_d0sig, dimuon_muminus_d0sig;
  // Fitted dimuon vertex and displacement from the reconstructed PV, mm.
  // Sentinels are -999 when a fit step fails. No MC vertex is used.
  std::vector<float> dimuon_vertex_x, dimuon_vertex_y, dimuon_vertex_z;
  std::vector<float> dimuon_vertex_chi2;
  std::vector<float> dimuon_flight_xyz, dimuon_flight_xyz_sig;

  // All accepted dimuons crossed with selected photons. The dimuon slot
  // links each Bs candidate to its dimuon hypothesis.
  std::vector<int> bs_dimuon_slot, bs_muplus_index, bs_muminus_index;
  std::vector<int> bs_photon_index;
  std::vector<float> bs_mass, bs_pt, bs_energy, bs_dimuon_mass;
  std::vector<float> bs_px, bs_py, bs_pz;
  // Measured photon four-vector from ReconstructedParticles (momentum is a
  // unit direction for photons; energy is the measured deposit).
  std::vector<float> bs_photon_px, bs_photon_py, bs_photon_pz;
  std::vector<float> bs_photon_energy;
  std::vector<int> bs_same_hemisphere;
  std::vector<float> bs_dimuon_thrust_cos, bs_photon_thrust_cos;
  std::vector<float> bs_thrust_cos;
};

struct Config {
  // Analysis choices, loaded from config/bs_reco*.json. Detector-response
  // assumptions live upstream in the Delphes card/EDM4hep production.
  double muon_mass_gev = 0.1056584;
  double vertex_max_chi2 = 25.;
  // The PV-assignment mask rejects tracks the event builder already used for
  // the PV. Bs0 products at Z-pole boosts are displaced, so nonprimary is
  // expected, but the cut is configurable (dev default off).
  bool require_nonprimary = false;
  double min_track_d0sig = 0.;
  double min_flight_xyz_mm = 0.;
  double min_vertex_flight_xyz_sig = 3.;
  // Dimuon mass window on the fitted momenta; negative bounds disable.
  double dimuon_mass_min_gev = -1.;
  double dimuon_mass_max_gev = -1.;
  // Bs storage window; the observed-peak study happens offline inside it.
  double bs_mass_min_gev = 4.5;
  double bs_mass_max_gev = 6.5;
  bool require_same_hemisphere = true;
};

inline float d0_significance_at_pv(
    const edm4hep::TrackState& track,
    const VertexingUtils::FCCAnalysesVertex& pv) {
  // Linearized transverse impact parameter of the helix at the fitted PV,
  // identical convention to lb_candidate_builder.h.
  const auto& pos = pv.vertex.position;
  const auto& cov = pv.vertex.covMatrix;
  const double s = std::sin(track.phi), c = std::cos(track.phi);
  const double d0 = track.D0 + pos.x * s - pos.y * c;
  // VertexFitterSimple writes [xx, yx, yy, zx, zy, zz] in this checkout.
  const double variance = track.covMatrix[0] + s * s * cov[0] -
                          2. * s * c * cov[1] + c * c * cov[2];
  return std::isfinite(variance) && variance > 0. && std::isfinite(d0) ?
      std::abs(d0) / std::sqrt(variance) : -999.f;
}

struct DimuonFit {
  bool linked = false, nonprimary = false, tracks_displaced = false;
  bool fit_attempted = false, valid = false, good = false;
  TVector3 plus_momentum, minus_momentum;
  float x = -999.f, y = -999.f, z = -999.f, chi2 = -999.f;
  float plus_d0 = -999.f, minus_d0 = -999.f;
  float plus_d0sig = -999.f, minus_d0sig = -999.f;
  float flight_xyz = -999.f, flight_xyz_sig = -999.f;
};

inline DimuonFit fit_dimuon(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const RVec<edm4hep::TrackState>& tracks,
    const VertexingUtils::FCCAnalysesVertex& pv,
    const RVec<bool>& primary_track_mask,
    int plus, int minus, const Config& config) {
  DimuonFit out;
  const auto plus_track = particles[plus].tracks_begin;
  const auto minus_track = particles[minus].tracks_begin;
  out.linked = plus_track < tracks.size() && minus_track < tracks.size() &&
               plus_track != minus_track;
  if (!out.linked) return out;
  out.nonprimary = plus_track < primary_track_mask.size() &&
                   minus_track < primary_track_mask.size() &&
                   !primary_track_mask[plus_track] &&
                   !primary_track_mask[minus_track];
  if (config.require_nonprimary && !out.nonprimary) return out;

  const auto signed_d0_at_pv = [&](const edm4hep::TrackState& track) {
    const auto& pos = pv.vertex.position;
    return static_cast<float>(track.D0 + pos.x * std::sin(track.phi) -
                              pos.y * std::cos(track.phi));
  };
  out.plus_d0 = signed_d0_at_pv(tracks[plus_track]);
  out.minus_d0 = signed_d0_at_pv(tracks[minus_track]);
  out.plus_d0sig = d0_significance_at_pv(tracks[plus_track], pv);
  out.minus_d0sig = d0_significance_at_pv(tracks[minus_track], pv);
  out.tracks_displaced = out.plus_d0sig >= config.min_track_d0sig &&
                         out.minus_d0sig >= config.min_track_d0sig;
  if (config.min_track_d0sig > 0. && !out.tracks_displaced) return out;

  RVec<edm4hep::TrackState> pair = {tracks[plus_track], tracks[minus_track]};
  out.fit_attempted = true;
  const auto fit = VertexFitterSimple::VertexFitter_Tk(2, pair);
  const auto& pos = fit.vertex.position;
  out.chi2 = fit.vertex.chi2;
  const auto& updated = fit.updated_track_momentum_at_vertex;
  const auto finite_momentum = [](const TVector3& p) {
    return std::isfinite(p.Px()) && std::isfinite(p.Py()) &&
           std::isfinite(p.Pz());
  };
  out.valid = fit.ntracks == 2 && updated.size() == 2 &&
              std::isfinite(pos.x) && std::isfinite(pos.y) &&
              std::isfinite(pos.z) && std::isfinite(out.chi2) &&
              out.chi2 >= 0.f && fit.vertex.primary != 1;
  if (!out.valid) return out;
  out.valid = finite_momentum(updated[0]) && finite_momentum(updated[1]);
  if (!out.valid) return out;
  out.plus_momentum = updated[0];
  out.minus_momentum = updated[1];
  out.x = pos.x; out.y = pos.y; out.z = pos.z;
  const auto& pv_pos = pv.vertex.position;
  const double dx = out.x - pv_pos.x, dy = out.y - pv_pos.y;
  const double dz = out.z - pv_pos.z;
  out.flight_xyz = std::hypot(dx, dy, dz);
  if (out.flight_xyz > 0.) {
    const auto& sc = fit.vertex.covMatrix;
    const auto& pc = pv.vertex.covMatrix;
    const double ux = dx / out.flight_xyz, uy = dy / out.flight_xyz,
                 uz = dz / out.flight_xyz;
    const double variance = ux * ux * (sc[0] + pc[0]) +
        uy * uy * (sc[2] + pc[2]) + uz * uz * (sc[5] + pc[5]) +
        2. * ux * uy * (sc[1] + pc[1]) + 2. * ux * uz * (sc[3] + pc[3]) +
        2. * uy * uz * (sc[4] + pc[4]);
    if (std::isfinite(variance) && variance > 0.) {
      out.flight_xyz_sig = out.flight_xyz / std::sqrt(variance);
    }
  }
  const FourMomentum dimuon = add(
      with_mass(out.plus_momentum, config.muon_mass_gev),
      with_mass(out.minus_momentum, config.muon_mass_gev));
  const float dmass = mass(dimuon);
  out.good = out.chi2 <= config.vertex_max_chi2 &&
             out.flight_xyz >= config.min_flight_xyz_mm &&
             (config.min_vertex_flight_xyz_sig <= 0. ||
              out.flight_xyz_sig >= config.min_vertex_flight_xyz_sig) &&
             (config.dimuon_mass_min_gev < 0. ||
              (std::isfinite(dmass) && dmass >= config.dimuon_mass_min_gev)) &&
             (config.dimuon_mass_max_gev < 0. ||
              (std::isfinite(dmass) && dmass <= config.dimuon_mass_max_gev));
  return out;
}

inline Result build(
    const RVec<edm4hep::ReconstructedParticleData>& particles,
    const RVec<edm4hep::TrackState>& tracks,
    const VertexingUtils::FCCAnalysesVertex& pv,
    const RVec<bool>& primary_track_mask,
    const RVec<int>& selected_muons,
    const RVec<int>& selected_photons,
    const RVec<float>& thrust,
    const Config& config) {
  Result out;
  if (thrust.size() >= 4) {
    out.thrust_value = thrust[0];
    out.thrust_x = thrust[1];
    out.thrust_y = thrust[2];
    out.thrust_z = thrust[3];
  }
  out.n_pv_tracks = pv.ntracks;
  const auto& pos = pv.vertex.position;
  out.pv_valid = pv.vertex.primary == 1 && pv.ntracks >= 2 &&
                 std::isfinite(pos.x) && std::isfinite(pos.y) &&
                 std::isfinite(pos.z) ? 1 : 0;
  if (out.pv_valid) {
    out.pv_x = pos.x; out.pv_y = pos.y; out.pv_z = pos.z;
  }

  struct Slot {
    int plus = -1, minus = -1;
    bool nonprimary = false;
    DimuonFit fit;
  };
  std::vector<Slot> slots;
  for (size_t a = 0; a < selected_muons.size(); ++a) {
    const int i = selected_muons[a];
    if (i < 0 || static_cast<size_t>(i) >= particles.size() ||
        particles[i].charge <= 0) continue;
    for (size_t b = 0; b < selected_muons.size(); ++b) {
      if (a == b) continue;
      const int j = selected_muons[b];
      if (j < 0 || static_cast<size_t>(j) >= particles.size() ||
          particles[j].charge >= 0) continue;
      Slot slot;
      slot.plus = i;
      slot.minus = j;
      ++out.n_muon_pairs;
      slot.fit = fit_dimuon(particles, tracks, pv, primary_track_mask,
                            i, j, config);
      slot.nonprimary = slot.fit.nonprimary;
      if (slot.fit.nonprimary) ++out.n_pairs_nonprimary;
      if (slot.fit.fit_attempted) ++out.n_vertex_fits;
      if (!slot.fit.valid) continue;
      ++out.n_dimuons_fit_valid;
      if (!slot.fit.good) continue;
      ++out.n_dimuons_fit_good;
      slots.push_back(slot);
    }
  }
  out.n_dimuons = static_cast<int>(slots.size());

  for (size_t s = 0; s < slots.size(); ++s) {
    const auto& slot = slots[s];
    const FourMomentum muplus =
        with_mass(slot.fit.plus_momentum, config.muon_mass_gev);
    const FourMomentum muminus =
        with_mass(slot.fit.minus_momentum, config.muon_mass_gev);
    const FourMomentum dimuon = add(muplus, muminus);
    const float dmass = mass(dimuon);
    out.dimuon_muplus_index.push_back(slot.plus);
    out.dimuon_muminus_index.push_back(slot.minus);
    out.dimuon_nonprimary.push_back(slot.nonprimary ? 1 : 0);
    out.dimuon_mass.push_back(dmass);
    out.dimuon_pt.push_back(
        static_cast<float>(std::hypot(dimuon.px, dimuon.py)));
    out.dimuon_px.push_back(dimuon.px);
    out.dimuon_py.push_back(dimuon.py);
    out.dimuon_pz.push_back(dimuon.pz);
    out.dimuon_energy.push_back(dimuon.energy);
    out.dimuon_muplus_px.push_back(muplus.px);
    out.dimuon_muplus_py.push_back(muplus.py);
    out.dimuon_muplus_pz.push_back(muplus.pz);
    out.dimuon_muplus_energy.push_back(muplus.energy);
    out.dimuon_muminus_px.push_back(muminus.px);
    out.dimuon_muminus_py.push_back(muminus.py);
    out.dimuon_muminus_pz.push_back(muminus.pz);
    out.dimuon_muminus_energy.push_back(muminus.energy);
    out.dimuon_muplus_d0.push_back(slot.fit.plus_d0);
    out.dimuon_muminus_d0.push_back(slot.fit.minus_d0);
    out.dimuon_muplus_d0sig.push_back(slot.fit.plus_d0sig);
    out.dimuon_muminus_d0sig.push_back(slot.fit.minus_d0sig);
    out.dimuon_vertex_x.push_back(slot.fit.x);
    out.dimuon_vertex_y.push_back(slot.fit.y);
    out.dimuon_vertex_z.push_back(slot.fit.z);
    out.dimuon_vertex_chi2.push_back(slot.fit.chi2);
    out.dimuon_flight_xyz.push_back(slot.fit.flight_xyz);
    out.dimuon_flight_xyz_sig.push_back(slot.fit.flight_xyz_sig);

    for (int g : selected_photons) {
      if (g < 0 || static_cast<size_t>(g) >= particles.size()) continue;
      const auto& gamma = particles[g];
      const FourMomentum photon = {gamma.momentum.x, gamma.momentum.y,
                                   gamma.momentum.z, gamma.energy};
      const FourMomentum bs = add(dimuon, photon);
      const float bmass = mass(bs);
      ++out.n_bs_before_mass_window;
      if (!std::isfinite(bmass) || bmass < config.bs_mass_min_gev ||
          bmass > config.bs_mass_max_gev) continue;
      ++out.n_bs_before_hemisphere;
      // Thrust-axis sign is arbitrary, so the same-hemisphere requirement is
      // sign-invariant: the dimuon and the photon must be in the same
      // hemisphere as EACH OTHER (lambda x neutral product rule of the
      // Lambda_b builder). Requiring cos(candidate, thrust) > 0 would reject
      // half of the true signal on the arbitrary axis sign.
      const auto cos_of = [&](const FourMomentum& p) {
        if (thrust.size() < 4) return -999.f;
        const double norm = std::hypot(std::hypot(thrust[1], thrust[2]),
                                       thrust[3]);
        const double pnorm = std::hypot(std::hypot(p.px, p.py), p.pz);
        return norm > 0. && pnorm > 0. ?
            static_cast<float>((p.px * thrust[1] + p.py * thrust[2] +
                                p.pz * thrust[3]) / (pnorm * norm)) : -999.f;
      };
      const float dimuon_cos = cos_of(dimuon);
      const float photon_cos = cos_of(photon);
      const float thrust_cos = cos_of(bs);
      const bool same_hemisphere = dimuon_cos != -999.f &&
          photon_cos != -999.f && dimuon_cos * photon_cos > 0.f;
      if (config.require_same_hemisphere && !same_hemisphere) continue;
      ++out.n_bs;
      out.bs_dimuon_slot.push_back(static_cast<int>(s));
      out.bs_muplus_index.push_back(slot.plus);
      out.bs_muminus_index.push_back(slot.minus);
      out.bs_photon_index.push_back(g);
      out.bs_mass.push_back(bmass);
      out.bs_pt.push_back(static_cast<float>(std::hypot(bs.px, bs.py)));
      out.bs_energy.push_back(bs.energy);
      out.bs_dimuon_mass.push_back(dmass);
      out.bs_px.push_back(bs.px);
      out.bs_py.push_back(bs.py);
      out.bs_pz.push_back(bs.pz);
      out.bs_photon_px.push_back(photon.px);
      out.bs_photon_py.push_back(photon.py);
      out.bs_photon_pz.push_back(photon.pz);
      out.bs_photon_energy.push_back(photon.energy);
      out.bs_same_hemisphere.push_back(same_hemisphere ? 1 : 0);
      out.bs_dimuon_thrust_cos.push_back(dimuon_cos);
      out.bs_photon_thrust_cos.push_back(photon_cos);
      out.bs_thrust_cos.push_back(thrust_cos);
    }
  }
  return out;
}

}  // namespace FCCAnalyses::BsMuMuGammaBuilder

#endif
