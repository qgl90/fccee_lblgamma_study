"""Minimal declarative lxhtc task (fccanalysis-style).

Each job runs in a private scratch dir and writes its files there; when the
command succeeds lxhtc transfers the declared `produces` files to
<output_dir>/<dest_subdir>/ (xrdcp for EOS, verified), like fccanalysis'
outputDir -> outputDirEos/eosType copy at the end of a batch job.

    python3 lxhtc.py prepare examples/hello_task.py --task-dir /afs/.../hello \\
        [--output-dir /eos/user/<u>/<user>/hello --eos-type eosuser] [-a 3]
    python3 lxhtc.py local  /afs/.../hello -j 2
    python3 lxhtc.py submit /afs/.../hello --dry-run
"""
import os

TASK = {
    "name": "hello",
    # {args} are the per-job arguments; the command runs inside the job's scratch dir.
    "command": "echo hello from $(hostname) job $LXHTC_JOBID args {args} > result.txt; "
               "for i in 1 2; do echo part $i > part_$i.dat; done",
    "flavour": "espresso",
    "request_memory": "500 MB",
    # final destination root; override at prepare time with --output-dir / --eos-type
    "output_dir": os.environ.get("HELLO_OUT", "/eos/user/%s/%s/lxhtc_hello" % (
        os.environ.get("USER", "u")[0], os.environ.get("USER", "user"))),
    "eos_type": None,        # None: guessed from the path (/eos/user -> eosuser, /eos/lhcb -> eoslhcb)
    "verify": "size",
}


def jobs(args):
    n = int(args[0]) if args else 3
    for i in range(n):
        yield {"id": "hello_%03d" % i, "args": [i, i * i],
               "dest_subdir": "job_%03d" % i,           # like fccanalysis' <process>/ subdir
               "produces": ["result.txt", "part_*.dat"]}  # names or globs in the scratch dir
