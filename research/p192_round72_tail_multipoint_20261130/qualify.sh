#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_tail_multipoint_20261130
run=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification}
test ! -e "$out"
mkdir -p "$out"
sha256sum "$study/build/diagnostic" research/p192_round72_extractor_20261130/build/evidence research/p192_round72_extractor_20261130/evidence.cpp > "$out/pre-call.sha256"
for arm in 0 1 2 3; do
  for mode in small p192; do
    timeout --verbose --signal=TERM --kill-after=2s 120s "$study/build/diagnostic" --check "$run/$mode-$arm.json" > "$out/$mode-$arm.stdout" 2> "$out/$mode-$arm.stderr"
  done
done
for mode in small p192; do
  research/p192_round72_extractor_20261130/build/evidence "--mutate-$mode" "$run/$mode-3.json" "$out/$mode.corrupt.json" > "$out/$mode-mutate.stdout"
  set +e
  timeout --verbose --signal=TERM --kill-after=2s 120s "$study/build/diagnostic" --check "$out/$mode.corrupt.json" > "$out/$mode-corrupt.stdout" 2> "$out/$mode-corrupt.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/$mode-corrupt.exit-status.txt"
  test "$status" = 1
  test "$(cat "$out/$mode-corrupt.stderr")" = 'full native replay differs'
  gzip -n "$out/$mode.corrupt.json"
done
"$study/build/diagnostic" --audit "$run" "$out/AUDIT.json" > "$out/audit.stdout" 2> "$out/audit.stderr"
cmp "$run/AUDIT.json" "$out/AUDIT.json"
sha256sum "$study/build/diagnostic" research/p192_round72_extractor_20261130/build/evidence research/p192_round72_extractor_20261130/evidence.cpp > "$out/post-call.sha256"
cmp "$out/pre-call.sha256" "$out/post-call.sha256"
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/scientific-freeze-check.txt"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
