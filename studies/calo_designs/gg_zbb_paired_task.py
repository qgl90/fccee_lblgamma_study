"""lxhtc task for a private same-event Zbb detector comparison.

Arguments: immutable runtime directory, model directory, first Pythia seed,
number of chunks, generated events per chunk and optional generation scenario.
A job stages paired candidate tables, the complete generated-event roster,
input hashes, and any generator proposal metadata.
"""
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TASK = {
    'name': 'gg_zbb_paired',
    'command': 'bash {args}',
    'output_dir': str(REPO / 'outputs/studies/gg_zbb_paired_20261213/batch_validation'),
    'flavour': 'longlunch',
    'accounting_group': 'group_u_FCC.local_gen',
    'request_cpus': 4,
    'request_memory': '6 GB',
    'request_disk': '2 GB',
    'want_os': 'el9',
    'verify': 'adler32',
}


def jobs(args):
    if len(args) not in (5, 6):
        raise ValueError('expected runtime_dir model_dir seed_base chunks events_per_chunk [sample]')
    runtime, model = map(Path, args[:2])
    first, chunks, events = map(int, args[2:5])
    sample = args[5] if len(args) == 6 else 'inclusive'
    if sample not in ('inclusive', 'bd_kst_k0pi0_gamma'):
        raise ValueError(f'unrecognised generation scenario: {sample}')
    if not runtime.is_absolute() or not model.is_absolute():
        raise ValueError('runtime and model paths must be absolute and visible on the workers')
    if not (1 <= first <= first + chunks - 1 <= 900000000 and events > 0):
        raise ValueError('invalid seed range or event count')
    launcher = runtime / 'worker' / 'gg_zbb_paired_job.sh'
    if not launcher.is_file():
        raise ValueError(f'freeze the paired worker at {launcher} before preparing a task')
    for i in range(chunks):
        key = f'chunk_{first + i:09d}'
        yield dict(id=key, args=[str(launcher), str(runtime), str(model), first + i, events], dest_subdir=key,
                   env={'GG_PAIRED_SAMPLE': sample, 'GG_PAIRED_REPO': str(REPO)}, produces=['paired.tar.gz'],
                   meta={'generated_events': events, 'seed': first + i, 'sample': sample})
