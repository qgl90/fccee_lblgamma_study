#!/usr/bin/env bash
set -euo pipefail

repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
fcc_dir="$repo_dir/external/FCCAnalyses"
expected_branch=rquaglia/pre-edm4hep1
expected_commit=0315db1e2941e2886813cb645193e348f3863d5d
cores=${1:-4}

if [[ ! -e "$fcc_dir" ]]; then
    # The pinned commit is one local commit on top of a public one; see tools/fccanalyses/README.md.
    echo "Cloning FCCAnalyses into $fcc_dir"
    mkdir -p "$(dirname "$fcc_dir")"
    git clone --no-checkout https://github.com/HEP-FCC/FCCAnalyses.git "$fcc_dir"
    git -C "$fcc_dir" fetch "$repo_dir/tools/fccanalyses/setup_0315db1.bundle" "refs/heads/$expected_branch:refs/heads/$expected_branch"
    git -C "$fcc_dir" checkout -B "$expected_branch" "refs/heads/$expected_branch"
fi
if [[ ! -d "$fcc_dir/.git" ]]; then
    echo "Not a git checkout: $fcc_dir" >&2
    exit 1
fi

actual_branch=$(git -C "$fcc_dir" branch --show-current)
actual_commit=$(git -C "$fcc_dir" rev-parse HEAD)
if [[ "$actual_branch" != "$expected_branch" || "$actual_commit" != "$expected_commit" ]]; then
    echo "FCCAnalyses revision mismatch: $actual_branch $actual_commit" >&2
    echo "Expected: $expected_branch $expected_commit" >&2
    exit 1
fi

echo "Building FCCAnalyses from $actual_branch at $actual_commit"
if [[ -n $(git -C "$fcc_dir" status --porcelain) ]]; then
    echo "Local FCCAnalyses source edits are present and will be included in the build."
fi

cd "$fcc_dir"
# The pre-edm4hep1 setup script pins Key4hep 2024-03-10.
set +u
source ./setup.sh
set -u
command -v fccanalysis
fccanalysis build -j "$cores"

mkdir -p "$repo_dir/outputs/build"
{
    printf 'branch=%s\ncommit=%s\nkey4hep_stack=%s\n' \
        "$actual_branch" "$actual_commit" "$KEY4HEP_STACK"
    printf 'tracked_diff_sha256=%s\n' "$(git diff --binary HEAD | sha256sum | cut -d ' ' -f 1)"
    printf 'working_tree_status:\n'
    git status --short
} > "$repo_dir/outputs/build/fccanalyses_revision.txt"
echo "Build manifest: $repo_dir/outputs/build/fccanalyses_revision.txt"
