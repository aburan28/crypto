#!/bin/bash
# Thin native orchestration; finite correctness/capacity stages, no timing claim.
set -euo pipefail
stage=${1:?qualify, control26 or main}
label=${2:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$stage" == qualify || "$stage" == control26 || "$stage" == main ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-local-20261130"
out=/workspace/recovery-tools/conductor-local-runs/inverse-$stage-$label
bash "$local_study/git-custody.sh" "$out" inverse
sha256sum "$local_study/inverse-run.sh" "$local_study/inverse-pre-build.sha256" "$local_study/inverse-built.sha256" >> "$out/pre-call.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
unset CONDUCTOR_ISOGENY_PROGRESS
ulimit -v 12582912
binary=/workspace/recovery-tools/focused-inverse-target/release/conductor-isogeny
library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
library_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
if [[ "$stage" == qualify ]]; then
  cd /workspace/recovery-tools/qualification-cwd
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/conductor-qualify-frozen-20261130 "$binary" "$library" "$library_sha" "$out/raw")
else
  sha256sum -c "$local_study/inverse-qualification.sha256" > "$out/qualification-check.txt"
  export CONDUCTOR_ISOGENY_PROGRESS="$out/progress.jsonl"
  if [[ "$stage" == control26 ]]; then
    cmd=(timeout --kill-after=5s 300s "$binary" isogeny-evaluate --input "$repo/$study/twist-transport-20261119/case0-main.txt" --out "$out/result.json" --native-library "$library" --native-sha256 "$library_sha" --twist-scale 2 --max-window 4096 --block 4096 --projective-batch 64)
  else
    sha256sum -c "$local_study/inverse-prerequisites.sha256" > "$out/control-check.txt"
    cmd=(timeout --kill-after=5s 1800s "$binary" isogeny-evaluate --input "$repo/$study/rust-cm40-20261129/main.txt" --out "$out/result.json" --native-library "$library" --native-sha256 "$library_sha" --twist-scale 2 --max-window 1000000 --block 1000000 --projective-batch 64)
  fi
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
pwd > "$out/cwd.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage preserved at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == qualify ]]; then
  test -s "$out/raw/summary.json"
  rg -q '"Rust_complete_map_controls":18' "$out/stdout"
  rg -q '"PARI_reference_point_inputs":470' "$out/stdout"
  rg -q '"negative_controls":8' "$out/stdout"
else
  test -s "$out/result.json"
  tail -n 1 "$out/progress.jsonl" | rg -q '"phase":"map-complete"'
  if [[ "$stage" == control26 ]]; then
    set +e
    /workspace/recovery-tools/conductor-compare-target/release/conductor-compare-control "$out/result.json" /workspace/recovery-tools/control26-reference.json > "$out/comparison.json" 2> "$out/comparison.stderr"
    verification=$?
    set -e
    printf '%s\n' "$verification" > "$out/comparison.exit"
    test "$verification" -eq 0
    test ! -s "$out/comparison.stderr"
  fi
fi
echo "Stage completed at declared scope: $out"
