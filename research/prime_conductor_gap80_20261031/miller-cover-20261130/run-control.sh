#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/miller-cover-20261130
out=${1:?fresh absolute raw-output directory}
[[ "$out" = /workspace/recovery-tools/miller-cover-runs/* && ! -e "$out" ]]
test -z "$(git status --porcelain)"
branch=$(git branch --show-current)
head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench)' >/dev/null; then
  echo 'Existing numerical experiment is active; keep geometry control pending.' >&2
  exit 2
fi
mkdir -p "$out"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
printf 'branch=%s\nhead=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
sha256sum -c "$study/control.sha256" > "$out/source-check.txt"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/backend-check.txt"
uname -a > "$out/host.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
export MILLER_OUT="$out/coordinates.gpvec"
ulimit -v 2097152
cmd=(timeout --kill-after=5s 60s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/control3.gp")
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" = 0
test ! -s "$out/stderr"
grep -q '^PASS ' "$out/stdout"
test -s "$out/coordinates.gpvec"
