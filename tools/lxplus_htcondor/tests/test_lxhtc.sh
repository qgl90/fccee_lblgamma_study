#!/usr/bin/env bash
# Self-test without Condor: prepare, run locally, inject a failure, rerun only missing, dry-run submit.
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
export HELLO_OUT=$tmp/out
py=${PYTHON:-python3}
$py "$here/lxhtc.py" prepare "$here/examples/hello_task.py" --task-dir "$tmp/task" -a 4
$py "$here/lxhtc.py" local "$tmp/task" -j 2
$py "$here/lxhtc.py" status "$tmp/task" | grep -q "done=4"
# simulate a lost output -> job must be reported failed by output check on rerun
rm "$HELLO_OUT/hello_002.txt"; rm "$tmp/task/status/hello_002.json"
$py "$here/lxhtc.py" status "$tmp/task" | grep -q "new=1"
$py "$here/lxhtc.py" local "$tmp/task" --state missing | grep -q "hello_002: done"
# a job whose command fails is marked failed and can be selected for resubmission
sed -i 's/"command": "echo/"command": "false; echo/' "$tmp/task/task.json"
rm "$tmp/task/status/hello_001.json"
$py "$here/lxhtc.py" local "$tmp/task" --ids hello_001 || true
$py "$here/lxhtc.py" status "$tmp/task" | grep -q "failed=1"
$py "$here/lxhtc.py" submit "$tmp/task" --state failed --dry-run | grep -q "queue jobid from"
grep -qx hello_001 "$tmp/task"/queue_0.txt
$py "$here/lxhtc.py" logs "$tmp/task" hello_001 | grep -q '"state": "failed"'
echo "lxhtc self-test OK"
