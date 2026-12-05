#!/bin/bash
# Fixed order, three repeats per mode; L0 diagnostic, no admitted timing ratio.
set -euo pipefail
out=${1:?fresh panel directory prepared by gate}
repo=$(git rev-parse --show-toplevel)
mkdir "$out/raw"
binary=/workspace/recovery-tools/focused-preinverse-target/release/conductor-isogeny
library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
library_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
input="$repo/research/prime_conductor_gap80_20261031/twist-transport-20261119/case0-main.txt"
reference=/workspace/recovery-tools/control26-reference.json
index=0
for mode in preinverse generic generic preinverse preinverse generic; do
  index=$((index+1))
  row="$out/raw/$index-$mode"
  mkdir "$row"
  export CONDUCTOR_POLY_REDUCTION="$mode" CONDUCTOR_NORM_STRATEGY=batch
  export CONDUCTOR_ISOGENY_PROGRESS="$row/progress.jsonl"
  sha256sum "$input" "$binary" "$library" "$reference" > "$row/pre-call.sha256"
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$row/start-utc.txt"
  cmd=(timeout --kill-after=5s 300s "$binary" isogeny-evaluate --input "$input" --out "$row/result.json" --native-library "$library" --native-sha256 "$library_sha" --twist-scale 2 --max-window 4096 --block 4096 --projective-batch 64)
  printf '%q ' "${cmd[@]}" > "$row/command.txt"
  printf '\n' >> "$row/command.txt"
  TIMEFORMAT=$'real_s=%R\nuser_s=%U\nsys_s=%S'
  set +e
  { time "${cmd[@]}" > "$row/stdout" 2> "$row/stderr"; } 2> "$row/process-time.txt"
  status=$?
  set -e
  printf '%s\n' "$status" > "$row/exit"
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$row/end-utc.txt"
  test "$status" = 0
  test ! -s "$row/stderr"
  set +e
  /workspace/recovery-tools/focused-preinverse-target/release/conductor-preinverse-compare "$row/result.json" "$reference" batch "$mode" > "$row/comparison.json" 2> "$row/comparison.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$row/comparison.exit"
  test "$status" = 0
  test ! -s "$row/comparison.stderr"
done
printf 'Six completed full33-point comparisons, three per mode; timing admission not established.\n' > "$out/panel-complete.txt"
