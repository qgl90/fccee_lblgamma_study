#!/usr/bin/env python3
"""Count direct generated Lambda_b -> Lambda0(p pi) gamma decays, both signs."""

import argparse
from collections import Counter
import json
from pathlib import Path

import uproot

from check_charge_efficiency import generated_chains


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    with uproot.open(args.input) as root:
        n_events = root["events"].num_entries
    chains = generated_chains(args.input, n_events)
    signs = Counter(item["sign"] for event in chains for item in event)
    result = {"input": str(args.input), "input_events": n_events,
              "generated_direct_decays": sum(signs.values()),
              "generated_Lambda_b": signs[1], "generated_anti_Lambda_b": signs[-1],
              "events_with_at_least_one_direct_decay": sum(bool(event) for event in chains),
              "events_with_multiple_direct_decays": sum(len(event) > 1 for event in chains),
              "definition": "direct generated Lambda_b/anti-Lambda_b -> Lambda0(p pi) gamma; both charge conjugates"}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
