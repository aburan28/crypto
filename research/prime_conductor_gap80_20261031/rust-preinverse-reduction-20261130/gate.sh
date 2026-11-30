#!/bin/bash
set -euo pipefail
out=${1:?fresh stage output}
test ! -e "$out"
test -f /workspace/recovery-tools/conductor42-runs/dual-a/exit || { echo 'wait for the original frozen dual before numerical controls' >&2; exit 2; }
if pgrep -f '^/workspace/recovery-tools/focused-candidate-target/release/conductor-isogeny isogeny-evaluate' > /dev/null; then
  echo 'original frozen map still active' >&2; exit 2
fi
test -z "$(git status --porcelain)" || { echo 'publish source first' >&2; exit 2; }
revision=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$revision" = "$remote"
mkdir -p "$out"
printf 'owner-authorized Git checkpoint\nbranch=%s\ncommit=%s\nremote=%s\n' "$branch" "$revision" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
study=research/prime_conductor_gap80_20261031/rust-preinverse-reduction-20261130
sha256sum -c "$study/run-manifest.sha256" > "$out/source-check.txt"
sha256sum -c research/prime_conductor_gap80_20261031/rust-runtime-20261129/reference-fixtures.sha256 > "$out/reference-check.txt"
sha256sum -c research/prime_conductor_gap80_20261031/rust-runtime-20261129/pari-data.sha256 > "$out/pari-data-check.txt"
sha256sum "$study/README.md" "$study/gate.sh" "$study/run.sh" "$study/panel26.sh" > "$out/pre-call.sha256"
