#!/bin/bash
# Task-scoped owner-authorized Git checkpoint; no S3 upload asserted.
set -euo pipefail
out=${1:?fresh output directory}
repo=$(git rev-parse --show-toplevel)
cd "$repo"
test ! -e "$out"
test -z "$(git status --porcelain)" || { echo 'publish changes before execution' >&2; exit 2; }
branch=$(git branch --show-current)
revision=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$revision" = "$remote"
mkdir -p "$out"
printf 'owner-authorized Git custody\nbranch=%s\ncommit=%s\nremote=%s\n' "$branch" "$revision" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
study=research/prime_conductor_gap80_20261031
sha256sum -c "$study/rust-batch-norm-20261130/run-manifest.sha256" > "$out/pre-run-check.txt"
sha256sum -c "$study/rust-runtime-20261129/reference-fixtures.sha256" > "$out/reference-check.txt"
sha256sum -c "$study/rust-runtime-20261129/pari-data.sha256" > "$out/pari-data-check.txt"
sha256sum "$study/rust-batch-norm-20261130/README.md" "$study/rust-batch-norm-20261130/run.sh" "$study/rust-batch-norm-20261130/gate.sh" "$study/rust-batch-norm-20261130/control26.sh" > "$out/pre-call.sha256"
