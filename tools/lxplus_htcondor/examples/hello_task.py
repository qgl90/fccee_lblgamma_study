"""Minimal declarative lxhtc task (fccanalysis-style).

    python3 lxhtc.py prepare examples/hello_task.py --task-dir /afs/.../hello
    python3 lxhtc.py local /afs/.../hello -j 2
    python3 lxhtc.py submit /afs/.../hello --dry-run
"""
import os

OUT = os.environ.get("HELLO_OUT", "/tmp/%s/lxhtc_hello_out" % os.environ.get("USER", "user"))

TASK = {
    "name": "hello",
    # {args} are the per-job arguments; the command runs inside a private scratch dir.
    "command": "echo hello from $(hostname) job $LXHTC_JOBID args {args} > result.txt",
    "flavour": "espresso",
    "request_memory": "500 MB",
    "output_root": OUT,
}


def jobs(args):
    n = int(args[0]) if args else 3
    for i in range(n):
        yield {"id": "hello_%03d" % i, "args": [i, i * i],
               # copy result.txt from the scratch dir to its final location (cp or xrdcp for /eos)
               "stage_out": [["result.txt", "%s/hello_%03d.txt" % (OUT, i)]],
               # the job only counts as done if these exist and are non-empty
               "outputs": ["%s/hello_%03d.txt" % (OUT, i)]}
