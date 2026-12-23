#!/usr/bin/env python3
"""Sum compact templates from valid LXHTC outputs without counting missing inputs."""

import argparse
from collections import Counter
import json
from pathlib import Path
from urllib.parse import urlsplit


def merge(task, allow_partial=False, unusable=None):
    jobs = [json.loads(line) for line in (task/'jobs.jsonl').read_text().splitlines()]
    unusable = unusable or {}
    sources = {j['id']: j['meta']['source'] for j in jobs}
    for key, record in unusable.items():
        if sources.get(key) != record['source'] or not record['reason'] or record['entries'] <= 0:
            raise ValueError(f'{key}: unusable-file declaration does not match the campaign')
    if len({j['id'] for j in jobs}) != len(jobs) or len({j['meta']['source'] for j in jobs}) != len(jobs):
        raise ValueError('campaign repeats a job ID or source')
    output = Path(json.loads((task/'task.json').read_text())['output_dir'])
    columns = ('fit_columns', 'tail_columns', 'mass_edges_gev', 'score_edges')
    schema = None
    totals = {k: Counter() for k in ('fit_counts', 'tail_counts')}
    coverage = []
    incomplete = {}
    excluded = {}
    for j in jobs:
        job_id, source = j['id'], j['meta']['source']
        status_path = task/'status'/f'{job_id}.json'
        if not status_path.is_file():
            incomplete[job_id] = 'missing status'
            continue
        status = json.loads(status_path.read_text())
        if status['state'] == 'failed' and job_id in unusable:
            excluded[job_id] = unusable[job_id]
            continue
        if status['state'] != 'done':
            incomplete[job_id] = status['state']
            continue
        path = output/j['dest_subdir']/'charged_templates.json'
        raw = path.read_bytes()
        transfers = status['transfers']
        if (len(transfers) != 1 or transfers[0]['verify'] != 'adler32'
                or Path(urlsplit(transfers[0]['destination']).path.lstrip('/')) != Path(str(path).lstrip('/'))
                or transfers[0]['bytes'] != len(raw)):
            raise ValueError(f'{job_id}: output does not match the verified transfer')
        data = json.loads(raw)
        args = j['args']
        planned = min(int(args[args.index('--limit')+1]), data['entries']) if '--limit' in args else data['entries']
        if (source != data['source'] or data['processed'] != planned
                or not 0 <= data['top_candidates'] <= planned or planned == 0):
            raise ValueError(f'{job_id}: wrong input or entry coverage')
        current = {k: data[k] for k in columns}
        if schema is None:
            schema = current
        if current != schema:
            raise ValueError(f'{job_id}: inconsistent template schema')
        for name, counts in totals.items():
            for *key, n in data[name]:
                counts[tuple(key)] += n
        coverage.append(dict(id=job_id, source=source, entries=data['entries'], processed=planned,
                             top_candidates=data['top_candidates'], podio_version=data['podio_version']))
    if incomplete and not allow_partial:
        raise ValueError(f'{len(incomplete)}/{len(jobs)} jobs incomplete; run again after validation, or use --partial for a diagnostic')
    if not coverage:
        raise ValueError('no verified output files')
    processed = sum(c['processed'] for c in coverage)
    n_top = sum(c['top_candidates'] for c in coverage)
    if sum(totals['fit_counts'].values()) != n_top or sum(totals['tail_counts'].values()) != sum(
        n for key, n in totals['fit_counts'].items() if schema['score_edges'][key[-1]] >= .97
    ):
        raise ValueError('merged template counts do not close')
    return dict(**schema, task=str(task), jobs_total=len(jobs), jobs_used=len(coverage),
                processed=processed, top_candidates=n_top, incomplete=incomplete, coverage=coverage,
                excluded_unusable=excluded,
                **{name: [[*k, n] for k, n in sorted(counts.items())] for name, counts in totals.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('task', type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--partial', action='store_true', help='diagnostic only; missing or failed jobs are listed and excluded')
    p.add_argument('--unusable', type=Path, help='explicit source, entries and reason per irrecoverable failed job')
    a = p.parse_args()
    exclusions = json.loads(a.unusable.read_text()) if a.unusable else None
    r = merge(a.task, a.partial, exclusions)
    a.out.write_text(json.dumps(r, allow_nan=False, separators=(',', ':'))+'\n')
    print(f"{r['jobs_used']}/{r['jobs_total']} verified files, {r['processed']} events, {r['top_candidates']} top candidates")


if __name__ == '__main__':
    main()
