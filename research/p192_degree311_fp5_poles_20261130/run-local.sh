#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_fp5_poles_20261130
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
 if test -f "$out/build/executable.sha256"; then
  sha256sum -c "$out/build/executable.sha256" > "$out/build/post-call-check.txt" 2>&1
  if test "$?" -ne 0; then rc=1; fi
 fi
 date -u +%FT%TZ > "$out/end-utc.txt"
 printf '%s\n' "$rc" > "$out/wrapper.exit"
 find "$out" -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
 exit "$rc"
}
trap finish EXIT
run() {
 local label=$1; shift
 printf '%q ' "$@" >> "$out/commands.sh"; printf '\n' >> "$out/commands.sh"
 set +e
 (ulimit -v 2097152; "$study/build/frozen-timed_exec" "$out/$label.resource.json" timeout --signal=TERM --kill-after=5s 180s taskset -c 0 "$@") > "$out/$label.stdout" 2> "$out/$label.stderr"
 local rc=$?
 set -e
 printf '%s\n' "$rc" > "$out/$label.exit"
 return "$rc"
}
run p192 "$study/build/frozen-poles" --p192 "$out/p192.json"
