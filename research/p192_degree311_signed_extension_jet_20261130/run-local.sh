#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_signed_extension_jet_20261130
out=${1:-$study/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out"
cp "$study/FROZEN_INPUTS.sha256" "$out/pre-call.sha256"
date -u +%FT%TZ > "$out/start-utc.txt"
run() {
 local label=$1;shift
 printf '%q ' "$@" >> "$out/commands.sh";printf '\n' >> "$out/commands.sh"
 set +e
 (ulimit -v 2097152; "$study/build/frozen-timed_exec" "$out/$label.resource.json" timeout --signal=TERM --kill-after=5s 120s taskset -c 0 "$@") > "$out/$label.stdout" 2> "$out/$label.stderr"
 local rc=$?
 set -e
 printf '%s\n' "$rc" > "$out/$label.exit"
 return "$rc"
}
for mode in toy p192 carrier; do
 run "$mode" "$study/build/frozen-dispatch" "--$mode" "$out/$mode.json"
done
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/post-call-check.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
