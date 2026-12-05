#!/bin/bash
set -euo pipefail
stage=${1:?qualify-batch, qualify-individual, control26 or original80}
label=${2:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$stage" =~ ^(qualify-batch|qualify-individual|control26|original80)$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-batch-norm-20261130"
out="/workspace/recovery-tools/conductor-batch-runs/$stage-$label"
bash "$local_study/gate.sh" "$out"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
unset CONDUCTOR_ISOGENY_PROGRESS
export CONDUCTOR_NORM_STRATEGY=batch
ulimit -v 12582912
binary=/workspace/recovery-tools/focused-batch-target/release/conductor-isogeny
library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
library_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
if [[ "$stage" == qualify-* ]]; then
  export CONDUCTOR_NORM_STRATEGY="${stage#qualify-}"
  cd /workspace/recovery-tools/qualification-cwd
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/conductor-qualify-frozen-20261130 "$binary" "$library" "$library_sha" "$out/raw")
else
  sha256sum -c "$local_study/qualification.sha256" > "$out/qualification-check.txt"
  if [[ "$stage" == control26 ]]; then
    record=$(python3 tools/benchrec.py init --slug conductor-batch-norm-l0 --problem isogeny:batch-norm-diagnostic)
    printf '%s\n' "$record" > "$out/bench-record.txt"
    cmd=(python3 tools/benchrec.py run "$record" -- bash "$local_study/control26.sh" "$out")
  else
    sha256sum -c "$local_study/control.sha256" > "$out/control-check.txt"
    export CONDUCTOR_ISOGENY_PROGRESS="$out/progress.jsonl"
    cmd=(timeout --kill-after=5s 60s "$binary" isogeny-evaluate --input "$repo/$study/local-20261119/target80-33points.txt" --out "$out/result.json" --native-library "$library" --native-sha256 "$library_sha" --twist-scale 1 --max-window 500000000000 --block 64 --projective-batch 64)
  fi
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
printf '%s\n' "$CONDUCTOR_NORM_STRATEGY" > "$out/norm-strategy.txt"
TIMEFORMAT=$'real_s=%R\nuser_s=%U\nsys_s=%S'
set +e
{ time "${cmd[@]}" > "$out/stdout" 2> "$out/stderr"; } 2> "$out/process-time.txt"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage retained: $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == qualify-* ]]; then
  rg -q '"Rust_complete_map_controls":18' "$out/stdout"
  rg -q '"PARI_reference_point_inputs":470' "$out/stdout"
  rg -q '"negative_controls":8' "$out/stdout"
elif [[ "$stage" == control26 ]]; then
  test -s "$out/control-PASS.txt"
else
  test -s "$out/result.json"
  tail -n1 "$out/progress.jsonl" | rg -q '"phase":"map-complete"'
fi
