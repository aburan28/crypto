#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_extractor_20261130
run=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification}
mkdir -p "$out"
test ! -e "$out/byte-replay.txt"
sha256sum "$study/build/diagnostic" "$study/build/evidence" "$study/evidence.cpp" > "$out/qualification-pre-call.sha256"
for mode in small p192; do
  timeout --verbose --signal=TERM --kill-after=2s 120s "$study/build/diagnostic" "--$mode" "$out/$mode.diagnostic.json" > "$out/$mode-byte-replay.stdout" 2> "$out/$mode-byte-replay.stderr"
  cmp "$run/$mode.json" "$out/$mode.diagnostic.json"
  printf '%s: exact byte equality\n' "$mode" >> "$out/byte-replay.txt"
  "$study/build/evidence" --transport "$run/$mode.json" "$out/$mode.compact.json" > "$out/$mode-transport.stdout"
  "$study/build/evidence" "--mutate-$mode" "$run/$mode.json" "$out/$mode.corrupt.json" > "$out/$mode-mutation.stdout"
  set +e
  timeout --verbose --signal=TERM --kill-after=2s 120s "$study/build/diagnostic" --check "$out/$mode.corrupt.json" > "$out/$mode-corrupt-replay.stdout" 2> "$out/$mode-corrupt-replay.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/$mode-corrupt-exit-status.txt"
  test "$status" = 1
  test "$(cat "$out/$mode-corrupt-replay.stderr")" = 'full native replay differs'
  gzip -n "$out/$mode.diagnostic.json" "$out/$mode.diagnostic.json.progress.jsonl" "$out/$mode.compact.json" "$out/$mode.corrupt.json"
done
"$study/build/evidence" --audit "$run" "$out/AUDIT.json" > "$out/audit.stdout" 2> "$out/audit.stderr"
sha256sum "$study/build/diagnostic" "$study/build/evidence" "$study/evidence.cpp" > "$out/qualification-post-call.sha256"
cmp "$out/qualification-pre-call.sha256" "$out/qualification-post-call.sha256"
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/scientific-freeze-check.txt"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
