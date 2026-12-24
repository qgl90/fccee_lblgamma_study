"""Exact input-file entry number for multithreaded Stage 1 (PI 2026-12-06, docs/EVENT_ENTRY_MT_REVIEW_2026-12-06.md).

event_entry = rdfentry_ is not the input tree entry when RDataFrame runs with implicit MT (all Condor
jobs, --ncpus 4). This adds two columns, on only when STAGE1_INPUT_ENTRY=1 (yaml: stage1.input_entry: true):
  input_entry      entry of the event in its input EDM4hep file
  input_file_hash  32-bit hash of the input "file/tree" string (RSampleInfo::AsString), for multi-file jobs
Method: DefinePerSample runs at the start of every task with RSampleInfo::EntryRange() (the task's first
tree entry); a per-slot counter starts there and is incremented on every entry by a pass-through Filter
placed before any other node, so it counts all entries in the task in order. ROOT >= 6.28.
event_entry is unchanged (it seeds the photon smearing and labels the BDT split).
"""
import os

import ROOT

_CPP = r"""
#include <atomic>
#include <cstdint>
#include <string>
#include <vector>
#include <ROOT/RDF/RSampleInfo.hxx>
namespace FCCInputEntry {
inline std::vector<std::uint64_t> &next_() { static std::vector<std::uint64_t> v; return v; }
inline std::vector<std::uint64_t> &task_() { static std::vector<std::uint64_t> v; return v; }
inline void init(unsigned nslots) { next_().assign(nslots, 0); task_().assign(nslots, ~0ull); }
// per task: unique id (high 24 bits) | first entry of the task (low 40 bits)
inline std::uint64_t begin_task(unsigned slot, const ROOT::RDF::RSampleInfo &info) {
  static std::atomic<std::uint64_t> ntask{0};
  (void)slot;
  return ((ntask++ & 0xffffffull) << 40) | (static_cast<std::uint64_t>(info.EntryRange().first) & 0xffffffffffull);
}
inline unsigned file_hash(const ROOT::RDF::RSampleInfo &info) {
  return static_cast<unsigned>(std::hash<std::string>{}(info.AsString()) & 0xffffffffu);
}
inline unsigned long long next(unsigned slot, std::uint64_t task) {
  if (task != task_()[slot]) { task_()[slot] = task; next_()[slot] = task & 0xffffffffffull; }
  return next_()[slot]++;
}
}
"""


def enabled():
    return os.environ.get("STAGE1_INPUT_ENTRY", "") == "1"


def attach(df):
    """Call on the raw input dataframe, before any Filter or Define that filters."""
    if not hasattr(ROOT, "FCCInputEntry"):
        ROOT.gInterpreter.Declare(_CPP)
    ROOT.FCCInputEntry.init(df.GetNSlots())
    return (df.DefinePerSample("_input_task", "FCCInputEntry::begin_task(rdfslot_, rdfsampleinfo_)")
              .DefinePerSample("input_file_hash", "FCCInputEntry::file_hash(rdfsampleinfo_)")
              .Define("input_entry", "FCCInputEntry::next(rdfslot_, _input_task)")
              .Filter("input_entry < 0xffffffffffffffffull", "input_entry counter (pass-through)"))


def columns():
    return ["input_entry", "input_file_hash"] if enabled() else []
