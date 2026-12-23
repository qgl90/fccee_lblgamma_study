// Generate exactly N retained Z -> b bbar events, each carrying one forced
// B0/anti-B0 -> K*0 gamma, K*0 -> K0 pi0 chain, and write one immutable
// HepMC2 file that every detector card reads.
//
// Forcing uses the Pythia EvtGen plugin (`Pythia8Plugins/EvtGen.h`) and the
// `_SIGNAL` aliases of evtgen/Bd2KstGammaK0Pi0.dec. The plugin collects every
// stopped +-511 it can force (a B*0 or heavier b hadron that EvtGen turns into
// a B0 is included, because the plugin rescans the decay tree it builds) and
// picks exactly one of them: its pick plus accept-with-probability-1/n
// rejection makes that choice exactly uniform over the m candidates, which is
// why the proposal correction is the integer m and not a continuous weight.
// m is recorded per event, recovered exactly by inverting the plugin's
// returned weight w = (1-b)^m, m = ln(1-w)/ln(1-b), b being the alias
// branching fraction. All other b hadrons (the opposite b included) keep their
// inclusive EvtGen decay, so the sample is a Z -> b bbar sample in which one B
// was forced, not a sample of forced raw decays and not a physical
// branching-ratio sample.
//
// One detail of the plugin matters for the opposite b: it builds the signal
// alias's background list by `EvtParticleDecayList::matchingDecay`, which does
// not match the aliased `Kst0_K0Pi0` daughter against the generic `K*0`, so the
// generic `K*0 gamma` mode stays in the table used for non-forced candidates.
// That leaves the opposite b's physical B(B0 -> K*0 gamma) untouched (no O(B)
// suppression); at O(B^2) a non-forced B0 can still reach the same final state,
// which is part of the natural sample. It also makes the alias's proposal
// fraction b = 4.33e-5/(1 + 4.33e-5) rather than exactly 4.33e-5, which only
// enters m through ln(1-w)/ln(1-b) and cancels.
//
// The plugin's returned weight is kept only as provenance: b is the
// alias branching fraction from the decay file and the weight says nothing
// about B(K*0 -> K0 pi0), which the alias forces to 1.0. Normalise with
//     N_Z B_Zbb * B(B0 -> K*0 gamma) * B(K*0 -> K0 pi0)
//              * sum_retained(m * eps) / attempts,
// where attempts counts every Pythia event generated and eps is a
// truth-free selection. See `<output>.summary.json`.
#include <HepMC3/WriterAsciiHepMC2.h>
#include <Pythia8/Pythia.h>
#include <Pythia8Plugins/EvtGen.h>
#include <Pythia8Plugins/HepMC3.h>

#include <algorithm>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kB0 = 511, kKst0 = 313, kK0 = 311, kKs0 = 310, kKl0 = 130,
              kPhoton = 22;

// Forced-parent status codes set by Pythia8Plugins/EvtGen.h.
constexpr int kSignalStatus = 95, kOscSignalStatus = 96;
constexpr double kVertexClosureGeV = 2e-4, kBeamClosureGeV = 1e-2;

// Access to the protected decay-table update: the plugin installs the EvtGen
// decay tables into Pythia lazily, on its first decay() call, which is too late
// for the first event. Installing them up front keeps every event identical.
class RadiativeDecays : public Pythia8::EvtGenDecays {
 public:
  RadiativeDecays(Pythia8::Pythia* pythia, const std::string& inclusive,
                  const std::string& pdl)
      : Pythia8::EvtGenDecays(pythia, inclusive, pdl) {}
  void installDecayTables() { updateData(true); }
};

double aliasBranching(const Pythia8::EvtGenDecays& decays, int pdg) {
  const auto it = decays.signals.find(pdg);
  if (it == decays.signals.end() || it->second.bfs.empty())
    throw std::runtime_error("no _SIGNAL alias with a branching fraction for pdg " +
                             std::to_string(pdg));
  return it->second.bfs[0];
}

std::vector<int> daughters(const Pythia8::Event& event, int index) {
  std::vector<int> out;
  if (index <= 0 || event[index].daughter1() <= 0) return out;
  for (int d = event[index].daughter1(); d <= event[index].daughter2(); ++d)
    out.push_back(d);
  return out;
}

std::string describe(const Pythia8::Event& event, int index) {
  std::string out = "index " + std::to_string(index) + " id " +
                    std::to_string(event[index].id()) + " status " +
                    std::to_string(event[index].status()) + " daughters";
  for (int d : daughters(event, index))
    out += " [" + std::to_string(d) + "]id=" + std::to_string(event[d].id());
  return out;
}

double residual(const Pythia8::Vec4& p) {
  return std::max({std::abs(p.e()), std::abs(p.px()), std::abs(p.py()), std::abs(p.pz())});
}

void verifyVertex(const Pythia8::Event& event, int parent, const std::vector<int>& children,
                  double& largest) {
  Pythia8::Vec4 sum;
  for (int d : children) sum += event[d].p();
  const double delta = residual(sum - event[parent].p());
  if (!(delta <= kVertexClosureGeV))
    throw std::runtime_error("forced decay four-momentum residual " + std::to_string(delta) +
                             " GeV: " + describe(event, parent));
  largest = std::max(largest, delta);
}

double eventResidual(const Pythia8::Event& event) {
  Pythia8::Vec4 stable;
  for (int i = 1; i < event.size(); ++i)
    if (event[i].isFinal()) stable += event[i].p();
  return residual(stable - event[0].p());
}

// Verify the forced chain and return the neutral-kaon state (kKs0 or kKl0).
// `oscillated` reports a B0 decayed after B0 -> anti-B0 mixing, which the
// plugin records as a one-daughter step before the signal decay.
int verifyChain(const Pythia8::Event& event, int forced, bool* oscillated,
                double& largest) {
  *oscillated = false;
  if (std::abs(event[forced].id()) != kB0)
    throw std::runtime_error("forced parent is not a B0 or anti-B0: " +
                             describe(event, forced));
  int start = forced;
  std::vector<int> bDaughters = daughters(event, start);
  // The plugin may insert a neutral-B copy while preventing double mixing.
  // A copy alone is not an oscillation. Validate the actual terminal decay.
  while (bDaughters.size() == 1 && std::abs(event[bDaughters[0]].id()) == kB0) {
    verifyVertex(event, start, bDaughters, largest);
    const int next = bDaughters[0];
    *oscillated |= event[next].id() != event[start].id();
    start = next;
    bDaughters = daughters(event, start);
  }
  if (bDaughters.size() != 2)
    throw std::runtime_error("forced B0 does not have exactly two daughters: " +
                             describe(event, start));
  verifyVertex(event, start, bDaughters, largest);
  int kst = -1;
  bool photon = false;
  for (int d : bDaughters) {
    if (event[d].id() == kPhoton)
      photon = true;
    else if (std::abs(event[d].id()) == kKst0)
      kst = d;
  }
  if (!photon || kst < 0)
    throw std::runtime_error("forced B0 does not decay to K*0 gamma: " +
                             describe(event, start));

  const std::vector<int> kstDaughters = daughters(event, kst);
  if (kstDaughters.size() != 2)
    throw std::runtime_error("forced K*0 does not have exactly two daughters: " +
                             describe(event, kst));
  verifyVertex(event, kst, kstDaughters, largest);
  int k0 = -1;
  bool pion = false;
  for (int d : kstDaughters) {
    if (std::abs(event[d].id()) == kK0)
      k0 = d;
    else if (std::abs(event[d].id()) == 111)
      pion = true;
  }
  if (k0 < 0 || !pion)
    throw std::runtime_error("forced K*0 does not decay to K0 pi0: " +
                             describe(event, kst));

  const std::vector<int> k0Daughters = daughters(event, k0);
  if (k0Daughters.size() != 1)
    throw std::runtime_error("inclusive K0 does not have exactly one daughter: " +
                             describe(event, k0));
  verifyVertex(event, k0, k0Daughters, largest);
  const int id = std::abs(event[k0Daughters[0]].id());
  if (id != kKs0 && id != kKl0)
    throw std::runtime_error("inclusive K0 did not produce a K_S0 or K_L0: " +
                             describe(event, k0));
  return id;
}

std::string quote(const std::string& text) {
  return std::string("\"") + text + "\"";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 8) {
    std::cerr << "usage: gg_write_radiative_hepmc CARD SEED EVENTS OUTPUT.hepmc "
                 "EVT_PDL INCLUSIVE.DEC SIGNAL.DEC\n";
    return 2;
  }
  try {
    const std::string card = argv[1];
    const int seed = std::stoi(argv[2]);
    const int target = std::stoi(argv[3]);
    const std::string output = argv[4], pdl = argv[5], inclusive = argv[6],
                      signal = argv[7];
    if (seed < 1 || seed > 900000000 || target < 1)
      throw std::runtime_error("invalid seed or event count");
    for (const std::string& path : {output, output + ".weights.csv",
                                    output + ".summary.json"})
      if (std::filesystem::exists(path))
        throw std::runtime_error("refusing to overwrite " + path);

    Pythia8::Pythia pythia;
    if (!pythia.readFile(card)) throw std::runtime_error("cannot read " + card);
    if (!pythia.readString("Random:setSeed = on") ||
        !pythia.readString("Random:seed = " + std::to_string(seed)))
      throw std::runtime_error("cannot set the Pythia random seed");
    if (!pythia.init()) throw std::runtime_error("Pythia initialisation failed");
    if (!pythia.settings.flag("HadronLevel:all") ||
        !pythia.settings.flag("HadronLevel:Hadronize"))
      throw std::runtime_error(
          "the EvtGen plugin needs Pythia hadronization: do not switch off "
          "HadronLevel in " + card);

    RadiativeDecays decays(&pythia, inclusive, pdl);
    decays.readDecayFile(signal);
    decays.installDecayTables();
    const double branching = aliasBranching(decays, kB0);
    const double antibranching = aliasBranching(decays, -kB0);
    if (!(branching > 1e-9 && branching < 1e-2) ||
        std::fabs(branching - antibranching) > 1e-9 * branching)
      throw std::runtime_error(
          "unusable _SIGNAL alias branching fraction (" +
          std::to_string(branching) + ", " + std::to_string(antibranching) +
          "): the alias must keep the physical inclusive value; a forced 1.0 "
          "makes the plugin decay other B0 candidates through the signal alias");

    const std::string tmpOutput = output + ".partial";
    const std::string tmpCsv = output + ".weights.csv.partial";
    const std::string tmpJson = output + ".summary.json.partial";
    HepMC3::Pythia8ToHepMC3 convert;
    HepMC3::WriterAsciiHepMC2 writer(tmpOutput.c_str());
    writer.set_precision(16);
    std::ofstream csv(tmpCsv);
    csv << "event,attempt,eligible_multiplicity,stopped_b0_predecay,"
           "plugin_weight,forced_index,forced_pdg,forced_status,oscillated,"
           "k0_state\n";
    csv << std::setprecision(17);

    long long attempts = 0, failures = 0, withoutCandidate = 0;
    long long rejectedClosure = 0, rejectedMultiplicity = 0;
    long long written = 0, charges[2] = {0, 0}, kaons[2] = {0, 0};
    long long stoppedTotal = 0, multiplicityTotal = 0, oscillatedTotal = 0;
    long long fewB = 0;
    std::map<int, long long> bHist;
    double maxVertexResidual = 0., maxBeamResidual = 0.;
    while (written < target) {
      if (!pythia.next()) {
        if (++failures > 10) throw std::runtime_error("too many generator failures");
        continue;
      }
      ++attempts;
      const Pythia8::Event& event = pythia.event;
      long long stopped = 0;
      Pythia8::Vec4 before;
      std::vector<int> bHadrons;
      for (int i = 1; i < event.size(); ++i) {
        const Pythia8::Particle& particle = event[i];
        if (!particle.isFinal()) continue;
        before += particle.p();
        if (particle.status() == 93 || particle.status() == 94) continue;
        const int id = particle.id();
        if (std::abs(id) == kB0) ++stopped;
        if (pythia.particleData.isHadron(id) &&
            std::abs(pythia.particleData.heaviestQuark(id)) == 5)
          bHadrons.push_back(id);
      }
      const double weight = decays.decay();
      if (weight < 0) throw std::runtime_error("EvtGen decay failed");
      if (weight == 0) {
        ++withoutCandidate;
        continue;
      }
      const double ratio = std::log1p(-weight) / std::log1p(-branching);
      const int multiplicity = static_cast<int>(std::lround(ratio));
      if (multiplicity < 1 || std::fabs(ratio - multiplicity) > 1e-3 ||
          multiplicity < stopped)
        throw std::runtime_error("inconsistent signal-candidate multiplicity for "
                                 "event " + std::to_string(attempts));

      int forced = -1;
      for (int i = 1; i < event.size(); ++i) {
        const int status = std::abs(event[i].status());
        if (status != kSignalStatus && status != kOscSignalStatus) continue;
        if (forced >= 0)
          throw std::runtime_error("more than one forced signal parent in event " +
                                   std::to_string(attempts));
        forced = i;
      }
      if (forced < 0)
        throw std::runtime_error("no forced signal parent in event " +
                                 std::to_string(attempts));
      bool oscillated = false;
      const int k0State = verifyChain(event, forced, &oscillated, maxVertexResidual);
      const double beamResidual = eventResidual(event);
      if (!(beamResidual <= kBeamClosureGeV)) {
        // Unphysical secondary decays must not reach detector simulation. Keep
        // these proposals in the denominator and record their full possible rate.
        ++rejectedClosure;
        rejectedMultiplicity += multiplicity;
        std::cerr << "excluding non-conserving proposal " << attempts
                  << " (before EvtGen " << residual(before - event[0].p())
                  << " GeV, after EvtGen " << beamResidual << " GeV)\n";
        if (rejectedClosure > 1 + attempts / 1000)
          throw std::runtime_error("non-conserving proposal rate exceeds the generator quality gate");
        continue;
      }
      maxBeamResidual = std::max(maxBeamResidual, beamResidual);

      HepMC3::GenEvent hepmcEvent;
      if (!convert.fill_next_event(pythia, &hepmcEvent, static_cast<int>(written)))
        throw std::runtime_error("HepMC conversion failed");
      writer.write_event(hepmcEvent);
      if (writer.failed()) throw std::runtime_error("HepMC write failed");

      const int pdg = event[forced].id();
      if (pdg == kB0) ++charges[0]; else ++charges[1];
      if (k0State == kKs0) ++kaons[0]; else ++kaons[1];
      stoppedTotal += stopped;
      multiplicityTotal += multiplicity;
      for (int id : bHadrons) ++bHist[id];
      if (bHadrons.size() < 2) ++fewB;
      if (oscillated) ++oscillatedTotal;
      ++written;
      csv << written << ',' << attempts << ',' << multiplicity << ',' << stopped
          << ',' << weight << ',' << forced << ',' << pdg << ','
          << event[forced].status() << ',' << (oscillated ? 1 : 0) << ','
          << k0State << '\n';
    }
    writer.close();
    csv.close();
    if (csv.fail()) throw std::runtime_error("cannot write the weights sidecar");

    std::ofstream json(tmpJson);
    json << std::setprecision(17) << "{\n"
         << "  \"schema\": \"gg_write_radiative_hepmc/2\",\n"
         << "  \"four_momentum_closure\": {\"max_forced_vertex_residual_gev\": " << maxVertexResidual
         << ", \"max_stable_event_residual_gev\": " << maxBeamResidual << "},\n"
         << "  \"pythia_card\": " << quote(card) << ",\n"
         << "  \"seed\": " << seed << ",\n"
         << "  \"requested_events\": " << target << ",\n"
         << "  \"attempts\": " << attempts << ",\n"
         << "  \"retained\": " << written << ",\n"
         << "  \"no_signal_candidate_events\": " << withoutCandidate << ",\n"
         << "  \"rejected_global_closure_events\": " << rejectedClosure << ",\n"
         << "  \"rejected_global_closure_multiplicity\": " << rejectedMultiplicity << ",\n"
         << "  \"generator_failures\": " << failures << ",\n"
         << "  \"forced_parent_pdg\": {\"511\": " << charges[0]
         << ", \"-511\": " << charges[1] << "},\n"
         << "  \"forced_k0_state\": {\"310\": " << kaons[0] << ", \"130\": "
         << kaons[1] << "},\n"
         << "  \"forced_after_mixing\": " << oscillatedTotal << ",\n"
         << "  \"signal_alias_branching_fraction\": " << branching << ",\n"
         << "  \"multiplicity_total\": " << multiplicityTotal << ",\n";
      json << "  \"stopped_b0_predecay_total\": {\"value\": " << stoppedTotal
           << ", \"note\": \"final B0/anti-B0 present before EvtGen decay: a "
              "lower bound on eligible_multiplicity, because B*0 and heavier b "
              "hadrons become B0 inside EvtGen\"},\n"
           << "  \"b_hadrons_before_decay\": {";
      bool firstB = true;
      for (const auto& kv : bHist) {
        json << (firstB ? "" : ", ") << '"' << kv.first << "\": " << kv.second;
        firstB = false;
      }
      json << "},\n"
           << "  \"events_with_fewer_than_two_b_hadrons\": " << fewB << ",\n"
           << "  \"plugin_alias_notes\": {\n"
           << "    \"forced_choice\": \"exactly one of the m collected +-511 "
              "candidates is forced; the plugin's rndm.pick plus "
              "accept-with-probability-1/n rejection makes the choice exactly "
              "uniform over the m candidates\",\n"
           << "    \"multiplicity_recovery\": \"m = ln(1-w)/ln(1-b) with w the "
              "plugin's returned weight and b = signal_alias_branching_fraction "
              "(= 4.33e-5/(1+4.33e-5) for this decay file); the inversion is "
              "exact and is checked against an integer\",\n"
           << "    \"opposite_b\": \"EvtParticleDecayList::matchingDecay does "
              "not match the aliased Kst0_K0Pi0 daughter against the generic "
              "K*0, so the generic K*0 gamma mode stays in the inclusive table "
              "used for non-forced candidates: the opposite b keeps its "
              "physical B(B0 -> K*0 gamma) (no O(B) suppression); at O(B^2) a "
              "non-forced B0 may reach the same final state, which is part of "
              "the natural sample\"\n"
           << "  },\n"
           << "  \"proposal_correction\": {\n"
         << "    \"definition\": \"eligible_multiplicity = m = number of +-511 "
            "systems the EvtGen plugin collects in the event (B*0 and heavier b "
            "hadrons that become B0 inside EvtGen included), one of which is "
            "forced uniformly; m multiplies the event, it is the integer "
            "proposal correction, not a per-event weight\",\n"
         << "    \"column\": \"eligible_multiplicity in <output>.weights.csv\",\n"
         << "    \"total\": " << multiplicityTotal << "\n"
         << "  },\n"
         << "  \"plugin_weight\": \"plugin_weight in the CSV is the value "
            "returned by Pythia8Plugins/EvtGen.h, 1-(1-b)^n with b = "
            "signal_alias_branching_fraction; it is provenance only and is not "
            "used for normalisation\",\n"
         << "  \"normalisation\": {\n"
         << "    \"expected_signal_per_attempt\": \"B(B0->K*0 gamma) * "
            "B(K*0->K0 pi0) * sum_retained(eligible_multiplicity * eps) / "
            "attempts\",\n"
         << "    \"scale_to_data\": \"multiply by N_Z * B_Zbb "
            "(config/radiative_bf_reference.json); attempts is the denominator, "
            "so no-candidate events are already accounted for\",\n"
         << "    \"physical_factors\": {\n"
         << "      \"B0_to_Kst0_gamma\": {\"value\": 4.33e-05, \"source\": "
            "\"evtgen/DECAY.DEC: 0.000043300 K*0 gamma HELAMP 1.0 0.0 1.0 0.0 "
            "(reconstructed PDG2011)\"},\n"
         << "      \"Kst0_to_K0_pi0\": {\"value\": 0.3323, \"source\": "
            "\"evtgen/DECAY.DEC K*0 table: 0.3323 K0 pi0 VSS\"},\n"
         << "      \"Kst0_to_K0_pi0_isospin_third\": {\"value\": "
            "0.3333333333333333, \"note\": \"explicit 1/3 neutral-K* isospin "
            "approximation; carry a nuisance (cf. arXiv:2503.09772) rather than "
            "assuming data precision\"}\n"
         << "    }\n"
         << "  },\n"
         << "  \"note\": \"Z -> b bbar with one forced B0/anti-B0 -> K*0 gamma, "
            "K*0 -> K0 pi0 chain per event; K*0 -> K0 pi0 is forced to 1.0, so "
            "this is not a physical branching-ratio sample and the forced raw "
            "yield must not be quoted as one. K0 is inclusive (K_S0 and K_L0 "
            "from evtgen/DECAY.DEC) and every other b hadron, the opposite b "
            "included, decays inclusively\"\n"
         << "}\n";
    json.close();
    if (json.fail()) throw std::runtime_error("cannot write the summary sidecar");

    std::filesystem::rename(tmpOutput, output);
    std::filesystem::rename(tmpCsv, output + ".weights.csv");
    std::filesystem::rename(tmpJson, output + ".summary.json");

    std::cout << "Wrote " << written << " retained events (attempts " << attempts
              << ", no signal candidate " << withoutCandidate
              << ", generator failures " << failures << ")\n"
              << "Forced parents B0 " << charges[0] << ", anti-B0 " << charges[1]
              << "; forced K0 -> K_S0 " << kaons[0] << ", K_L0 " << kaons[1] << '\n'
              << "Proposal correction total " << multiplicityTotal
              << " (stopped B0/anti-B0 before decay " << stoppedTotal << ")\n";
  } catch (const std::exception& err) {
    std::cerr << err.what() << '\n';
    return 1;
  }
  return 0;
}
