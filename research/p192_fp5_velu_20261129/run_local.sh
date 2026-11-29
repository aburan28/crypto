#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
test "$#" = 1
task_output=$1
case "$task_output" in runs/local-*) ;; *) exit 2 ;; esac
task_binary=native/target/release/p192-fp5-velu
printf '%s  %s\n' 0c68529ef2dfb8c4f0cf78b90cbffd4db686c06fbc2b390036af177f4ceeb924 "$task_binary" | sha256sum -c -
mkdir -p runs
mkdir "$task_output"
git rev-parse HEAD > "$task_output/local-source-commit.txt"
sha256sum "$task_binary" native/src/lib.rs native/src/main.rs native/Cargo.lock PROTOCOL.md LOCAL_RUN_AMENDMENT.md run_local.sh > "$task_output/input-sha256.txt"
uname -a > "$task_output/host.txt"
date -u --iso-8601=ns > "$task_output/start-utc.txt"
set +e
timeout --verbose --signal=TERM --kill-after=1s 119s "$task_binary" --out "$task_output/result.json" > "$task_output/stdout.txt" 2> "$task_output/stderr.txt"
task_status=$?
set -e
date -u --iso-8601=ns > "$task_output/end-utc.txt"
printf '%s\n' "$task_status" > "$task_output/exit-status.txt"
find "$task_output" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$task_output/output-sha256.txt"
printf 'Local qualification exit=%s; artifacts=%s\n' "$task_status" "$task_output"
exit "$task_status"
