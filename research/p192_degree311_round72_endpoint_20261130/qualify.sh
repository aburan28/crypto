#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_round72_endpoint_20261130
original=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.v2.sha256"
mkdir -p "$out/build" "$out/checks"
cp "$study/FROZEN_INPUTS.v2.sha256" "$out/pre-replay.sha256"
bash "$study/build.sh" "$out/build/driver" -O2 > "$out/driver-build.stdout" 2> "$out/driver-build.stderr"
bash research/p192_degree311_quadratic_bridge_20261130/build.sh "$out/build/bridge" -O2 > "$out/bridge-build.stdout" 2> "$out/bridge-build.stderr"
bash research/p192_round72_tail_multipoint_20261130/build.sh "$out/build/extractor" -O2 > "$out/extractor-build.stdout" 2> "$out/extractor-build.stderr"
sha256sum "$out/build/driver" "$out/build/bridge" "$out/build/extractor" > "$out/replay-executables.sha256"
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
for id in ug_t16 ug_t17 ug_t256 ug_t257 us2_t16 us2_t17 us2_t256 us2_t257 zero_s0; do
 dir=$out/cases/$id
 mkdir -p "$dir"
 run "$id-transport" "$out/build/bridge" --transport "$original/cases/$id/source.json" "$dir/target.json"
 for endpoint in source target; do
  if [ "$endpoint" = source ]; then input=$original/cases/$id/source.json;else input=$dir/target.json;fi
  for arm in 0 1 2 3; do
   run "$id-$endpoint-arm$arm" "$out/build/extractor" --solve "$input" "$dir/$endpoint-arm$arm.json" "$arm"
  done
 done
 run "$id-replay" "$out/build/driver" --replay-case "$original" "$out" "$id" "$out/checks/$id.json"
done
run aggregate-replay "$out/build/driver" --aggregate-replay "$original" "$out" "$out/summary.json"
for mutation in y cost scalar removed; do
 run "$mutation-make" "$out/build/driver" --mutate "$mutation" "$original" "$out/mutant-$mutation.json"
 if run "$mutation-reject" "$out/build/driver" --check-mutant "$mutation" "$original" "$out/mutant-$mutation.json"; then
  printf 'Mutation unexpectedly accepted: %s\n' "$mutation" >&2;exit 1
 else
  rc=$?
  test "$rc" -eq 1
 fi
done
sha256sum -c "$study/FROZEN_INPUTS.v2.sha256" > "$out/post-replay-check.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
