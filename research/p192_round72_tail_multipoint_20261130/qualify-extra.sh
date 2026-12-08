#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_tail_multipoint_20261130
run=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification}
test -d "$out"
test ! -e "$out/scope-pre-call.sha256"
sha256sum "$study/build/scope_check" "$study/scope_check.cpp" > "$out/scope-pre-call.sha256"
"$study/build/scope_check" --check "$run" "$out/SCOPE.json" > "$out/scope.stdout" 2> "$out/scope.stderr"
for kind in prefix cm summary; do
  mutant="$out/scope-mutant-$kind"
  mkdir "$mutant"
  for input in "$run"/*.json "$run"/*.json.progress.jsonl; do
    ln -s "$(realpath "$input")" "$mutant/$(basename "$input")"
  done
  rm "$mutant/small-0.json"
  "$study/build/scope_check" "--mutate-$kind" "$run/small-0.json" "$mutant/small-0.json" > "$out/$kind-mutation.stdout"
  set +e
  "$study/build/scope_check" --check "$mutant" "$mutant/unexpected-pass.json" > "$out/$kind-scope.stdout" 2> "$out/$kind-scope.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/$kind-scope.exit-status.txt"
  test "$status" = 1
  case "$kind" in
    prefix) expected='F211 prefix scope count';;
    cm) expected='missing mandatory F211 CM object';;
    summary) expected='small summary differs from recomputed counters/statuses';;
  esac
  test "$(cat "$out/$kind-scope.stderr")" = "$expected"
  # These links were created immediately above; originals are never modified.
  find "$mutant" -maxdepth 1 -type l -delete
  gzip -n "$mutant/small-0.json"
done
sha256sum "$study/build/scope_check" "$study/scope_check.cpp" > "$out/scope-post-call.sha256"
cmp "$out/scope-pre-call.sha256" "$out/scope-post-call.sha256"
find "$out" -type f ! -name supplementary-output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/supplementary-output-sha256.txt"
