"""lxhtc task: run the charged radiative-leptonic loose diagnostic on disjoint central files."""
from pathlib import Path
import shlex

REPO = Path(__file__).resolve().parents[2]
STUDY = Path(__file__).resolve().parent
CATALOG = REPO / 'config/zbb_winter2023_full_file_list.txt'

TASK = {
    'name': 'bplus_lnugamma_central_loose',
    'command': ' '.join(shlex.quote(str(p)) for p in (STUDY / 'central_loose_job.sh', REPO)) + ' {args}',
    'output_dir': str(REPO / 'outputs/studies/bplus_lnugamma/central_batch_validation'),
    'flavour': 'espresso',
    'accounting_group': 'group_u_FCC.local_gen',
    'request_cpus': 1,
    'request_memory': '4 GB',
    'request_disk': '1 GB',
    'want_os': 'el9',
    'verify': 'adler32',
}


def jobs(args):
    if len(args) != 2:
        raise ValueError('expected number_of_files or @source-list, then events_per_file')
    selection, limit = args
    events = int(limit)
    inputs = [ln for ln in CATALOG.read_text().splitlines() if ln and not ln.startswith('#')]
    if events < 1:
        raise ValueError('invalid events per file')
    if selection.startswith('@'):
        sources = Path(selection[1:]).read_text().splitlines()
        if not sources or len(sources) != len(set(sources)) or not set(sources).issubset(inputs):
            raise ValueError('source list must contain distinct paths from the frozen central catalogue')
    else:
        files = int(selection)
        if not 1 <= files <= len(inputs):
            raise ValueError('invalid number of files')
        # Spread files over the catalogue instead of selecting one production region.
        sources = [inputs[(2*j+1)*len(inputs)//(2*files)] for j in range(files)]
    for path in sources:
        source = Path(path)
        key = source.stem
        yield dict(id=key, args=[str(source), events, key], dest_subdir=key,
                   produces=['central_loose.tar.gz'], meta={'source': str(source), 'requested': events})
