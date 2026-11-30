#!/bin/bash
# Capacity/correctness attempt only. No admitted wall-clock comparison.
set -euo pipefail
label=${1:?fresh label}
mode=${2:-original}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$mode" == original || "$mode" == threads4 ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
out=/workspace/recovery-tools/conductor-local-runs/main-$label
bash "$study/rust-local-20261130/git-custody.sh" "$out"
sha256sum -c "$study/rust-local-20261130/stage-prerequisites.sha256" > "$out/prerequisites-check.txt"
sha256sum "$study/rust-local-20261130/main.sh" "$study/rust-local-20261130/stage-prerequisites.sha256" >> "$out/pre-call.sha256"
native_library=/workspace/recovery-tools/libcrypto_flint_bridge.so
native_sha=e649a36452f71392e94259fcd14483f6363aa46b5f6a919b4acbbcc8acb32d28
if [[ "$mode" == threads4 ]]; then
  sha256sum -c "$study/rust-local-20261130/parallel-built.sha256" > "$out/parallel-binary-check.txt"
  sha256sum -c "$study/rust-local-20261130/parallel-prerequisites.sha256" > "$out/parallel-prerequisites-check.txt"
  sha256sum "$study/rust-local-20261130/parallel-bridge.c" "$study/rust-local-20261130/parallel-built.sha256" "$study/rust-local-20261130/parallel-prerequisites.sha256" >> "$out/pre-call.sha256"
  native_library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
  native_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
fi
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 12582912
cmd=(timeout --kill-after=5s 900s /workspace/recovery-tools/focused-conductor-target/release/conductor-isogeny isogeny-evaluate --input "$repo/$study/rust-cm40-20261129/main.txt" --out "$out/result.json" --native-library "$native_library" --native-sha256 "$native_sha" --twist-scale 2 --max-window 1000000 --block 1000000 --projective-batch 64)
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
pwd > "$out/cwd.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
if [[ "$status" -ne 0 ]]; then
  echo "Map attempt did not complete; raw output retained at $out" >&2
  exit "$status"
fi
test -s "$out/result.json"
test ! -s "$out/stderr"
echo "Map returned output; independent target/dual checks still required: $out"
