// Generate once, then pass the same HepMC2 file to each Delphes card.
#include <HepMC3/WriterAsciiHepMC2.h>
#include <Pythia8/Pythia.h>
#include <Pythia8Plugins/HepMC3.h>

#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
  if (argc != 5) {
    std::cerr << "usage: gg_write_pythia_hepmc CARD SEED EVENTS OUTPUT.hepmc\n";
    return 2;
  }
  try {
    const int seed = std::stoi(argv[2]);
    const int target = std::stoi(argv[3]);
    if (seed < 1 || seed > 900000000 || target < 1)
      throw std::runtime_error("invalid seed or event count");

    Pythia8::Pythia pythia;
    if (!pythia.readFile(argv[1]) || !pythia.readString("Random:setSeed = on") ||
        !pythia.readString("Random:seed = " + std::to_string(seed)) || !pythia.init())
      throw std::runtime_error("Pythia configuration or initialisation failed");

    HepMC3::Pythia8ToHepMC3 convert;
    HepMC3::WriterAsciiHepMC2 writer(argv[4]);
    writer.set_precision(16);
    int written = 0, failed = 0;
    while (written < target) {
      if (!pythia.next()) {
        if (++failed > 10) throw std::runtime_error("too many generator failures");
        continue;
      }
      HepMC3::GenEvent event;
      if (!convert.fill_next_event(pythia, &event, written))
        throw std::runtime_error("HepMC conversion failed");
      writer.write_event(event);
      if (writer.failed()) throw std::runtime_error("HepMC write failed");
      ++written;
    }
    writer.close();
    std::cout << "Wrote " << written << " generated events; rejected attempts: " << failed << '\n';
  } catch (const std::exception& err) {
    std::cerr << err.what() << '\n';
    return 1;
  }
}
