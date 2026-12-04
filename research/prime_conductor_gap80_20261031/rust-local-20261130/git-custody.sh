#!/bin/bash
# Owner-authorized task-scoped alternative to the S3-only checkpoint gate.
set -euo pipefail
out=${1:?fresh output directory}
mode=${2:-original}
[[ "$mode" == original || "$mode" == inverse ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
test ! -e "$out" || { echo 'fresh output required' >&2; exit 2; }
test -z "$(git status --porcelain)" || { echo 'publish local changes before launch' >&2; exit 2; }
branch=$(git branch --show-current)
head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$remote" = "$head" || { echo 'remote checkpoint does not match HEAD' >&2; exit 2; }
mkdir -p "$out"
printf 'owner-authorized Git custody, 2026-11-30\nbranch=%s\ncommit=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
study=research/prime_conductor_gap80_20261031
manifest="$study/rust-local-20261130/pre-run.sha256"
if [[ "$mode" == inverse ]]; then manifest="$study/rust-local-20261130/pre-run-inverse.sha256"; fi
sha256sum -c "$manifest" > "$out/pre-run-check.txt"
sha256sum -c "$study/rust-runtime-20261129/reference-fixtures.sha256" > "$out/reference-check.txt"
sha256sum -c "$study/rust-runtime-20261129/pari-data.sha256" > "$out/pari-data-check.txt"
sha256sum "$study/rust-local-20261130/README.md" "$study/rust-local-20261130/launch.sh" "$study/rust-local-20261130/git-custody.sh" > "$out/pre-call.sha256"
