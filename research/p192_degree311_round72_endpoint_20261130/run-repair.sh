#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_round72_endpoint_20261130
original=${1:-$study/runs/local-20261130-a}
fresh=${2:-$study/qualification/local-20261130-a}
out=${3:-$study/requalification/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/REPAIR_INPUTS.sha256"
mkdir -p "$out"
cp "$study/REPAIR_INPUTS.sha256" "$out/pre-call.sha256"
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
run bindings "$study/build/frozen-repair-bindings" --check "$original" "$fresh" "$out/bindings.json"
for type in y cost scalar removed; do
 run "$type-make" "$fresh/build/driver" --mutate "$type" "$original" "$out/mutant-$type.json"
 if run "$type-reject" "$fresh/build/driver" --check-mutant "$type" "$original" "$out/mutant-$type.json"; then
  printf 'Mutation accepted: %s\n' "$type" >&2;exit 1
 else
  rc=$?;test "$rc" -eq 1
 fi
done
run mutation-summary "$study/build/frozen-repair-bindings" --check-mutations "$out" "$out/summary.json"
sha256sum -c "$study/REPAIR_INPUTS.sha256" > "$out/post-call-check.txt"
date -u +%FT%TZ > "$out/end-utc.txt"
find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
