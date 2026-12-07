#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_public_coverage_20261130
original=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification/local-20261130-a}
test ! -e "$out"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
mkdir -p "$out/build"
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
 local label=$1;shift
 printf '%q ' "$@" >> "$out/commands.sh";printf '\n' >> "$out/commands.sh"
 set +e
 (ulimit -v 2097152; "$study/build/frozen-timed_exec" "$out/$label.resource.json" timeout --signal=TERM --kill-after=5s 120s taskset -c 0 "$@") > "$out/$label.stdout" 2> "$out/$label.stderr"
 local rc=$?
 set -e
 printf '%s\n' "$rc" > "$out/$label.exit"
 return "$rc"
}
run build bash "$study/build.sh" "$out/build/driver" -O2 || exit "$?"
chmod a-w "$out/build/driver"
sha256sum "$out/build/driver" > "$out/build/executable.sha256"
status=0
for target in public_Q mu_G relation_lambda_G; do
 for coverage in 1024 4096; do
  for arm in 0 1 2 3; do
   label=$target-c$coverage-arm$arm
   run "$label" "$out/build/driver" --case "$target" "$coverage" "$arm" "$out/$label.json" || status=1
   run "$label-compare" "$study/build/frozen-driver" --compare "$original/$label.json" "$out/$label.json" "$out/$label-compare.json" || status=1
  done
 done
done
run audit "$out/build/driver" --audit "$out" "$out/audit.json" || status=1
for kind in scalar witness cost missing-ledger omitted-check omitted-hash; do
 if run "$kind-make" "$study/build/frozen-driver" --mutate "$kind" "$original/public_Q-c1024-arm0.json" "$out/mutant-$kind.json"; then
  comparison=$out/public_Q-c1024-arm0.json
  case "$kind" in missing-ledger|omitted-check|omitted-hash) comparison=$out/mutant-$kind.json;; esac
  if run "$kind-reject" "$study/build/frozen-driver" --compare "$out/mutant-$kind.json" "$comparison" "$out/$kind-reject.json"; then
   printf 'Corruption accepted: %s\n' "$kind" >&2;status=1
  else
   rc=$?;if test "$rc" -ne 1; then status=1;fi
  fi
 else
  status=1
 fi
done
for kind in missing duplicate; do
 if run "audit-$kind-make" "$study/build/frozen-driver" --mutate-audit "$kind" "$original" "$out/audit-mutant-$kind.json"; then
  if run "audit-$kind-reject" "$study/build/frozen-driver" --check-audit "$out/audit-mutant-$kind.json" "$out/audit-$kind-reject.json"; then
   printf 'Audit corruption accepted: %s\n' "$kind" >&2;status=1
  else
   rc=$?;if test "$rc" -ne 1; then status=1;fi
  fi
 else
  status=1
 fi
done
exit "$status"
