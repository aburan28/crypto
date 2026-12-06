#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_quadratic_bridge_20261130
out=${1:-$study/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out"
git rev-parse HEAD > "$out/source-commit.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
ldd "$study/build/qualifier" > "$out/linked-libraries.txt"
cat /sys/fs/cgroup/cpu.max > "$out/cpu-max.txt"
cat /sys/fs/cgroup/memory.events > "$out/memory-events-before.txt"
cp "$study/FROZEN_INPUTS.sha256" "$out/pre-call.sha256"
status=0
for mode in toy p192; do
  set +e
  (ulimit -v 2097152; exec timeout --signal=TERM --kill-after=5s 120s taskset -c 0 "$study/build/qualifier" "--$mode" "$out/$mode.json") > "$out/$mode.stdout" 2> "$out/$mode.stderr"
  rc=$?
  set -e
  printf '%s\n' "$rc" > "$out/$mode.exit"
  if [ "$rc" -ne 0 ]; then status=$rc; break; fi
done
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/post-call-check.txt"
cat /sys/fs/cgroup/memory.events > "$out/memory-events-after.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
exit "$status"
