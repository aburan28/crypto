#!/bin/bash
# Same compiled native binary, fixed mode order, full33-point mathematical oracle.
set -euo pipefail
out=${1:?existing checkpointed output directory}
repo=$(git rev-parse --show-toplevel)
study=research/prime_conductor_gap80_20261031
binary=/workspace/recovery-tools/focused-batch-target/release/conductor-isogeny
library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
library_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 12582912
for mode in individual batch; do
  target="$out/$mode"
  mkdir "$target"
  export CONDUCTOR_NORM_STRATEGY="$mode" CONDUCTOR_ISOGENY_PROGRESS="$target/progress.jsonl"
  cmd=(timeout --kill-after=5s 300s "$binary" isogeny-evaluate --input "$repo/$study/twist-transport-20261119/case0-main.txt" --out "$target/result.json" --native-library "$library" --native-sha256 "$library_sha" --twist-scale 2 --max-window 4096 --block 4096 --projective-batch 64)
  printf '%q ' "${cmd[@]}" > "$target/command.txt"
  printf '\n' >> "$target/command.txt"
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$target/start-utc.txt"
  TIMEFORMAT=$'real_s=%R\nuser_s=%U\nsys_s=%S'
  set +e
  { time "${cmd[@]}" > "$target/stdout" 2> "$target/stderr"; } 2> "$target/process-time.txt"
  status=$?
  set -e
  printf '%s\n' "$status" > "$target/exit"
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$target/end-utc.txt"
  test "$status" -eq 0
  test ! -s "$target/stderr"
  set +e
  /workspace/recovery-tools/conductor-batch-compare-target/release/conductor-compare-control "$target/result.json" /workspace/recovery-tools/control26-reference.json "$mode" > "$target/comparison.json" 2> "$target/comparison.stderr"
  comparison=$?
  set -e
  printf '%s\n' "$comparison" > "$target/comparison.exit"
  test "$comparison" -eq 0
  test ! -s "$target/comparison.stderr"
done
printf 'PASS both full33-point outputs match prior PARI reference; actual inverse/reduction/product counters match frozen expectations.\n' > "$out/control-PASS.txt"
