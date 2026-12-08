#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_public_coverage_20261130
out=${1:-$study/runs/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out"
cp "$study/FROZEN_INPUTS.sha256" "$out/pre-call.sha256"
date -u +%FT%TZ > "$out/start-utc.txt"
finish() {
 local rc=$?
 trap - EXIT
 set +e
 sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/post-call-check.txt" 2>&1
 if test "$?" -ne 0; then rc=1; fi
 date -u +%FT%TZ > "$out/end-utc.txt"
 printf '%s\n' "$rc" > "$out/wrapper.exit"
 find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
 exit "$rc"
}
trap finish EXIT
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
status=0
for target in public_Q mu_G relation_lambda_G; do
 for coverage in 1024 4096; do
  for arm in 0 1 2 3; do
   label=$target-c$coverage-arm$arm
   run "$label" "$study/build/frozen-driver" --case "$target" "$coverage" "$arm" "$out/$label.json" || status=1
  done
 done
done
run audit "$study/build/frozen-driver" --audit "$out" "$out/audit.json" || status=1
exit "$status"
