"""One independent central file per job, with compact model-scored outputs."""
import json
from pathlib import Path
from shlex import quote

from central_loose_task import CATALOG, REPO

TASK = {
    'name': 'bplus_lnugamma_inclusive_templates',
    'command': 'env -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH '
               + quote(str(REPO/'myenv/bin/python')) + ' {args}',
    'env': {'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'PYTHONDONTWRITEBYTECODE': '1'},
    'flavour': 'longlunch',
    'accounting_group': 'group_u_FCC.local_gen',
    'request_cpus': 1,
    'request_memory': '4 GB',
    'request_disk': '1 GB',
    'want_os': 'el9',
    'verify': 'adler32',
    'extra_submit': ['max_materialize = 600'],
}


def jobs(args):
    if len(args) not in (1, 2):
        raise ValueError('expected SNAPSHOT [CANARY_SOURCE]')
    snapshot = Path(args[0]).resolve(strict=True)
    worker = snapshot/'studies/bplus_lnugamma/charged_inclusive_templates.py'
    if not worker.is_file():
        raise ValueError('missing frozen worker')
    report = json.loads((snapshot/'model/report.json').read_text())
    excluded = {s for split in report['split_sources'].values() for s in split}
    all_sources = [s for s in CATALOG.read_text().splitlines() if s and not s.startswith('#')]
    if len({Path(s).stem for s in all_sources}) != len(all_sources) or not excluded <= set(all_sources):
        raise ValueError('invalid source catalogue or frozen BDT splits')
    sources = [s for s in all_sources if s not in excluded]
    options = []
    if len(args) == 2:
        if args[1] not in sources:
            raise ValueError('canary must be in the independent central set')
        sources = [args[1]]
        options = ['--limit', '1000', '--block', '500']
    for s in sources:
        key = Path(s).stem
        yield dict(id=key, args=[str(worker),s,str(snapshot),*options],
                   dest_subdir=key, produces=['charged_templates.json'], meta={'source':s})
