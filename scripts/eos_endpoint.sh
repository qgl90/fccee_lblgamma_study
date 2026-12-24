# Sourced by the batch workers: the XRootD server of an /eos path.
eos_server() {
  case "$1" in
    /eos/user/*|/eos/home-*) echo root://eosuser.cern.ch ;;
    /eos/experiment/*) echo root://eospublic.cern.ch ;;
    /eos/*/*) local rest=${1#/eos/}; echo "root://eos${rest%%/*}.cern.ch" ;;
    *) echo "not an EOS path: $1" >&2; return 1 ;;
  esac
}
