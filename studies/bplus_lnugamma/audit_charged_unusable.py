#!/usr/bin/env python3
"""Record only failed files whose required EDM4hep metadata is demonstrably absent."""

import argparse
import json
from pathlib import Path

import uproot


def audit(task):
    jobs = [json.loads(line) for line in (task/'jobs.jsonl').read_text().splitlines()]
    excluded = {}
    for job in jobs:
        job_id = job['id']
        status_path = task/'status'/f'{job_id}.json'
        if not status_path.is_file() or json.loads(status_path.read_text())['state'] != 'failed':
            continue
        error = (task/'logs'/f'{job_id}.err').read_text()
        if "uproot.exceptions.KeyInFileError: not found: 'podio_metadata'" not in error:
            continue
        source = job['meta']['source']
        with uproot.open(source) as root:
            if 'podio_metadata' in root or 'events' not in root or root['events'].num_entries <= 0:
                continue
            excluded[job_id] = dict(source=source, entries=root['events'].num_entries,
                                    reason='Job failed on podio_metadata; direct ROOT inspection confirms required collection metadata absent.')
    return excluded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.task)
    args.out.write_text(json.dumps(result, indent=2)+'\n')
    print(f'Confirmed {len(result)} failed inputs without EDM4hep metadata ({sum(x["entries"] for x in result.values()):,} entries)')


if __name__ == '__main__':
    main()
