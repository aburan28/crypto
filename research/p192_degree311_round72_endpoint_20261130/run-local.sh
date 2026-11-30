#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_round72_endpoint_20261130
out=${1:-$study/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.v2.sha256"
mkdir -p "$out"
git rev-parse HEAD > "$out/launch-commit.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
cp "$study/FROZEN_INPUTS.v2.sha256" "$out/pre-call.sha256"
run() {
  local label=$1;shift
  printf '%q ' "$@" >> "$out/commands.sh";printf '\n' >> "$out/commands.sh"
  set +e
  (ulimit -v 2097152; "$study/build/frozen-timed_exec" "$out/$label.resource.json" timeout --signal=TERM --kill-after=5s 120s taskset -c 0 "$@") > "$out/$label.stdout" 2> "$out/$label.stderr"
  local rc=$?
  set -e
  printf '%s\n' "$rc" > "$out/$label.exit"
  if [ "$rc" -ne 0 ]; then date -u +%FT%TZ > "$out/failed-utc.txt";return "$rc";fi
}
run prepare "$study/build/frozen-driver-v2" --prepare "$out"
for id in ug_t16 ug_t17 ug_t256 ug_t257 us2_t16 us2_t17 us2_t256 us2_t257 zero_s0; do
  dir=$out/cases/$id
  run "$id-transport" "$study/build/frozen-bridge" --transport "$dir/source.json" "$dir/target.json"
  for endpoint in source target; do
    for arm in 0 1 2 3; do
      run "$id-$endpoint-arm$arm" "$study/build/frozen-extractor" --solve "$dir/$endpoint.json" "$dir/$endpoint-arm$arm.json" "$arm"
    done
  done
  run "$id-check" "$study/build/frozen-driver-v2" --check-case "$out" "$id" "$out/checks/$id.json"
done
run aggregate "$study/build/frozen-driver-v2" --aggregate-check "$out" "$out/summary.json"
sha256sum -c "$study/FROZEN_INPUTS.v2.sha256" > "$out/post-call-check.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
