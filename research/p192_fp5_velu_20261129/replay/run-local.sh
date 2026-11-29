#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-replay/runs/local-20261129-a}
test ! -e "$out"
sha256sum -c replay/INPUTS.sha256
mkdir -p "$out"
git rev-parse HEAD > "$out/source-commit.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
ldd replay/build/frozen-replay > "$out/linked-libraries.txt"
cat /sys/fs/cgroup/cpu.max > "$out/cpu-max.txt"
sha256sum replay/build/frozen-replay replay/replay.cpp replay/PROTOCOL.md \
    replay/run-local.sh runs/local-20261129T1954Z/result.json \
    basefield/local-20261129-a/result.json > "$out/pre-call.sha256"
set +e
(
    ulimit -v 2097152
    exec timeout --signal=TERM --kill-after=5s 120s taskset -c 0 \
        replay/build/frozen-replay runs/local-20261129T1954Z/result.json \
        basefield/local-20261129-a/result.json "$out/result.json"
) > "$out/stdout.txt" 2> "$out/stderr.txt"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit-status.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
sha256sum replay/build/frozen-replay replay/replay.cpp replay/PROTOCOL.md \
    replay/run-local.sh runs/local-20261129T1954Z/result.json \
    basefield/local-20261129-a/result.json > "$out/post-call.sha256"
cmp "$out/pre-call.sha256" "$out/post-call.sha256"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 \
    | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
exit "$status"
