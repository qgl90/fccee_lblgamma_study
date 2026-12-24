// Read HepMC2 with k4SimDelphes v00-03-01. Its shipped input reader returns
// argv[2] (the EDM4hep mapping) as the ROOT output path; use argv[3] instead.
#include "DelphesHepMCReader.h"
#include "DelphesMain.h"

#include <filesystem>
#include <iostream>

class PairedHepMCReader : public DelphesHepMCInputReader {
 public:
  std::string init(Delphes* delphes, int argc, char* argv[]) override {
    DelphesHepMCInputReader::init(delphes, argc, argv);
    return argv[3];
  }

  // The legacy wrapper calls the successful-read flag "finished". The main
  // loop already terminates when readEvent returns false.
  bool finished() const override { return false; }
};

int main(int argc, char* argv[]) {
  if (argc != 5) {
    std::cerr << "usage: gg_delphes_hepmc DETECTOR.tcl EDM_MAPPING.tcl OUTPUT.root INPUT.hepmc\n";
    return 2;
  }
  if (std::filesystem::exists(argv[3])) {
    std::cerr << "refusing to overwrite output: " << argv[3] << '\n';
    return 2;
  }
  PairedHepMCReader input;
  return doit(argc, argv, input);
}
