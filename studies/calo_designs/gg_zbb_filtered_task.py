"""lxhtc task for truth-filtered high-statistics Z->bb generation.

Arguments: frozen runtime dir, frozen all-flavour BDT model dir, first seed,
number of jobs, generated attempts per parallel process, processes per job.
Each job runs the truth-level neutral/direct-b prefilter, concatenates the
retained HepMC events, runs IDEA020 Delphes + Stage 1, and scores every
candidate with the frozen BDT.  All generated attempts are counted.
"""
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TASK = {
    'name': 'gg_zbb_filtered',
    'command': 'bash {args}',
    'output_dir': '/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_zbb_filtered_20261218',
    'eos_type': 'eoslhcb',
    'flavour': 'workday',
    'accounting_group': 'group_u_FCC.local_gen',
    'request_cpus': 4,
    'request_memory': '6 GB',
    'request_disk': '4 GB',
    'want_os': 'el9',
    'verify': 'adler32',
}


def jobs(args):
    if len(args) != 6:
        raise ValueError('expected runtime model seed_first chunks attempts_per_proc nprocs')
    runtime, model = Path(args[0]), Path(args[1])
    first, chunks, per, nproc = map(int, args[2:6])
    if not runtime.is_absolute() or not model.is_absolute():
        raise ValueError('runtime and model paths must be absolute')
    if first < 1 or chunks < 1 or per < 1 or nproc < 1 or nproc > 8:
        raise ValueError('invalid seed range or process/attempt count')
    worker = REPO / 'scripts/gg_zbb_filtered_job.sh'
    if not worker.is_file():
        raise ValueError(f'missing worker {worker}')
    for i in range(chunks):
        seed = first + nproc * i
        key = f'chunk_{seed:09d}'
        yield dict(
            id=key,
            args=[str(worker), str(runtime), str(model), str(seed), str(per), str(nproc), str(REPO)],
            dest_subdir=key,
            produces=['candidates.parquet', 'score_summary.json', 'filter_summary.json', 'provenance.json'],
            meta={'seed_base': seed, 'attempts': per * nproc, 'nprocs': nproc},
        )
