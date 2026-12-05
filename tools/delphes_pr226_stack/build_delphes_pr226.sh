#!/usr/bin/env bash
# Build Delphes PR #226 (0f85523) and k4SimDelphes v00-03-01 against key4hep 2023-04-08 (ROOT 6.26.10,
# EvtGen 02.02.00, Pythia8, EDM4hep 0.7.2, podio 0.16.2), so the EDM4hep output format is unchanged.
set -e
S=/localdisk2/rquaglia/fcc_stacks
source /cvmfs/sw.hsf.org/spackages7/key4hep-stack/2023-04-08/x86_64-centos7-gcc11.2.0-opt/urwcv/setup.sh >/dev/null 2>&1
cd $S/delphes_pr226; mkdir -p build; cd build
cmake .. -DCMAKE_INSTALL_PREFIX=$S/delphes_pr226/install -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=17 > ../cmake.log 2>&1
make -j12 install > ../make.log 2>&1
echo DELPHES_OK
export DELPHES_DIR=$S/delphes_pr226/install
export LD_LIBRARY_PATH=$DELPHES_DIR/lib:$DELPHES_DIR/lib64:$LD_LIBRARY_PATH
export CMAKE_PREFIX_PATH=$DELPHES_DIR:$CMAKE_PREFIX_PATH
export ROOT_INCLUDE_PATH=$DELPHES_DIR/include:$ROOT_INCLUDE_PATH
cd $S/k4SimDelphes; mkdir -p build; cd build
cmake .. -DCMAKE_INSTALL_PREFIX=$S/k4SimDelphes/install -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=17 -DDelphes_DIR=$DELPHES_DIR/lib/cmake/Delphes -DBUILD_TESTING=OFF > ../cmake.log 2>&1
make -j12 install > ../make.log 2>&1
echo K4SIMDELPHES_OK
