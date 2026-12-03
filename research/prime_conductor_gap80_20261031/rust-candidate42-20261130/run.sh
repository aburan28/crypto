#!/bin/bash
set -euo pipefail
stage=${1:?qualify, generate, verify or control26}
label=${2:?fresh label}
[[ "$stage" =~ ^(qualify|generate|verify|control26)$ && "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-candidate42-20261130"
runs=/workspace/recovery-tools/conductor42-runs
out="$runs/$stage-$label"
bash "$local_study/gate.sh" "$out"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
unset CONDUCTOR_ISOGENY_PROGRESS
export CONDUCTOR_NORM_STRATEGY=batch
ulimit -v 12582912
binary=/workspace/recovery-tools/focused-candidate-target/release/conductor-isogeny
library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
library_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
if [[ "$stage" == qualify ]]; then
  cd /workspace/recovery-tools/qualification-cwd
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/conductor-qualify-frozen-20261130 "$binary" "$library" "$library_sha" "$out/raw")
else
  sha256sum -c "$local_study/qualification.sha256" > "$out/qualification-check.txt"
  if [[ "$stage" == generate ]]; then
    cmd=(timeout --kill-after=5s 300s "$binary" isogeny-candidate --out "$out/raw" --native-library "$library" --native-sha256 "$library_sha" --degree-bits 42 --seed 2026113042 --q-draws 100000 --degree-trials 1000000 --point-trials 4096)
  elif [[ "$stage" == verify ]]; then
    previous="$runs/generate-$label"
    test "$(cat "$previous/exit")" = 0
    test ! -s "$previous/stderr"
    mkdir "$out/raw"
    cp "$previous/raw/candidate-audit.gpvec" "$out/raw/candidate-audit.gpvec"
    export CANDIDATE_AUDIT_INPUT="$out/raw/candidate-audit.gpvec" CANDIDATE_OUT="$out/raw"
    sha256sum "$previous/raw/candidate.json" "$CANDIDATE_AUDIT_INPUT" "$previous/raw/main.txt" >> "$out/pre-call.sha256"
    cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$local_study/check-source.gp")
  else
    sha256sum -c "$local_study/source-verified.sha256" > "$out/source-prerequisite-check.txt"
    export CONDUCTOR_ISOGENY_PROGRESS="$out/progress.jsonl"
    cmd=(timeout --kill-after=5s 300s "$binary" isogeny-evaluate --input "$repo/$study/twist-transport-20261119/case0-main.txt" --out "$out/result.json" --native-library "$library" --native-sha256 "$library_sha" --twist-scale 2 --max-window 4096 --block 4096 --projective-batch 64)
  fi
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
TIMEFORMAT=$'real_s=%R\nuser_s=%U\nsys_s=%S'
set +e
{ time "${cmd[@]}" > "$out/stdout" 2> "$out/stderr"; } 2> "$out/process-time.txt"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage retained at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == qualify ]]; then
  rg -q '"Rust_complete_map_controls":18' "$out/stdout"
  rg -q '"PARI_reference_point_inputs":470' "$out/stdout"
  rg -q '"negative_controls":8' "$out/stdout"
elif [[ "$stage" == generate ]]; then
  test -s "$out/raw/candidate.json"
  test -s "$out/raw/main.txt"
  test -s "$out/raw/candidate-audit.gpvec"
elif [[ "$stage" == verify ]]; then
  rg -q '^PASS generated source/auxiliary counts' "$out/stdout"
  test -s "$out/raw/source-certificate.gpvec"
  test -s "$out/raw/probe.txt"
else
  set +e
  /workspace/recovery-tools/conductor-batch-compare-target/release/conductor-compare-control "$out/result.json" /workspace/recovery-tools/control26-reference.json batch > "$out/comparison.json" 2> "$out/comparison.stderr"
  comparison=$?
  set -e
  printf '%s\n' "$comparison" > "$out/comparison.exit"
  test "$comparison" -eq 0
  test ! -s "$out/comparison.stderr"
fi
