# Generation environment: key4hep 2023-04-08 with Delphes PR #226 (0f85523) and k4SimDelphes v00-03-01
# rebuilt against it (local disk). Use as GEN_SETUP for scripts/produce_chunk.sh.
source /cvmfs/sw.hsf.org/spackages7/key4hep-stack/2023-04-08/x86_64-centos7-gcc11.2.0-opt/urwcv/setup.sh
S=/localdisk2/rquaglia/fcc_stacks
export DELPHES_DIR=$S/delphes_pr226/install
export PATH=$S/k4SimDelphes/install/bin:$DELPHES_DIR/bin:$PATH
export LD_LIBRARY_PATH=$S/k4SimDelphes/install/lib64:$S/k4SimDelphes/install/lib:$DELPHES_DIR/lib64:$DELPHES_DIR/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$DELPHES_DIR/include:$ROOT_INCLUDE_PATH
