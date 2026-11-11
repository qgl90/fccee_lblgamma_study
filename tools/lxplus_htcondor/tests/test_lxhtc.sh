#!/usr/bin/env bash
# Self-test without Condor: prepare, run locally, staged transfer to a destination,
# lost output detection, rerun of missing only, failure handling, dry-run submit.
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
py=${PYTHON:-python3}
L="$py $here/lxhtc.py"
$L prepare "$here/examples/hello_task.py" --task-dir "$tmp/task" -a 4 --output-dir "$tmp/out"
grep -q "\"output_dir\": \"$tmp/out\"" "$tmp/task/task.json"          # override applied
$L local "$tmp/task" -j 2
$L status "$tmp/task" | grep -q "done=4"
test -s "$tmp/out/job_002/result.txt"                                 # produces -> output_dir/subdir
test -s "$tmp/out/job_002/part_2.dat"                                 # glob expanded
! ls "$tmp"/out/job_002/*.part 2>/dev/null                            # no partial files left
grep -q '"method": "copy"' "$tmp/task/status/hello_002.json"
# lost output -> rerun only that job
rm -r "$tmp/out/job_002" "$tmp/task/status/hello_002.json"
$L status "$tmp/task" | grep -q "new=1"
$L local "$tmp/task" --state missing | grep -q "hello_002: done"
test -s "$tmp/out/job_002/result.txt"
# a produced file that is missing fails the job (no silent partial outputs)
sed -i 's/for i in 1 2; do/for i in; do/' "$tmp/task/task.json"
rm "$tmp/task/status/hello_001.json"
$L local "$tmp/task" --ids hello_001 || true
grep -q "no file matches produces pattern" "$tmp/task/status/hello_001.json"
# a failing command is marked failed and can be resubmitted
sed -i 's/"command": "echo/"command": "false; echo/' "$tmp/task/task.json"
rm "$tmp/task/status/hello_003.json"
$L local "$tmp/task" --ids hello_003 || true
$L status "$tmp/task" | grep -q "failed=2"
$L submit "$tmp/task" --state failed --dry-run | grep -q "queue jobid from"
grep -qx hello_003 "$tmp/task"/queue_0.txt
$L logs "$tmp/task" hello_003 | grep -q '"state": "failed"'
# /tmp destinations are refused for real submissions
$L submit "$tmp/task" --state failed --dry-run | grep -q "WARNING.*not on AFS"
# explicit stage_out pairs (rename on transfer) through the Python API
$py - "$here" "$tmp" <<'PY'
import sys; sys.path.insert(0, sys.argv[1]); import lxhtc
t = lxhtc.Task.create(sys.argv[2] + "/api", command="echo x > out.root")
t.add_jobs([{"id": "a", "stage_out": [["out.root", sys.argv[2] + "/api_out/chunk_7.root"]]}])
assert t.execute("a", local=True) == 0
assert open(sys.argv[2] + "/api_out/chunk_7.root").read() == "x\n"
PY
echo "lxhtc self-test OK"
