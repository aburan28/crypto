#!/bin/bash
# Thin orchestration: unchanged Rust arithmetic/serialization, independent PARI.
set -euo pipefail
stage=${1:?qualify, qualify4 or source}
label=${2:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$stage" == qualify || "$stage" == qualify4 || "$stage" == source ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
out=/workspace/recovery-tools/conductor-local-runs/$stage-$label
bash "$study/rust-local-20261130/git-custody.sh" "$out"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 12582912
native_library=/workspace/recovery-tools/libcrypto_flint_bridge.so
native_sha=e649a36452f71392e94259fcd14483f6363aa46b5f6a919b4acbbcc8acb32d28
if [[ "$stage" == qualify4 ]]; then
  sha256sum -c "$study/rust-local-20261130/parallel-built.sha256" > "$out/parallel-binary-check.txt"
  sha256sum "$study/rust-local-20261130/parallel-bridge.c" "$study/rust-local-20261130/parallel-built.sha256" >> "$out/pre-call.sha256"
  native_library=/workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
  native_sha=094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf
fi
if [[ "$stage" == qualify || "$stage" == qualify4 ]]; then
  cd /workspace/recovery-tools/qualification-cwd
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/conductor-qualify-frozen-20261130 /workspace/recovery-tools/focused-conductor-target/release/conductor-isogeny "$native_library" "$native_sha" "$out/raw")
else
  /workspace/recovery-tools/receipt-release-target/release/prepare-candidate-audit "$out/raw" > "$out/prepare.stdout" 2> "$out/prepare.stderr"
  export CANDIDATE_AUDIT_INPUT="$out/raw/candidate-audit.gpvec" CANDIDATE_OUT="$out/raw"
  sha256sum "$CANDIDATE_AUDIT_INPUT" >> "$out/pre-call.sha256"
  cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/rust-cm40-20261129/check-candidate.gp")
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
test "$status" -eq 0 || { echo "Stage failed; raw output retained at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == qualify || "$stage" == qualify4 ]]; then
  test -s "$out/raw/summary.json"
  rg -q '"Rust_complete_map_controls":18' "$out/stdout"
  rg -q '"PARI_reference_point_inputs":470' "$out/stdout"
  rg -q '"negative_controls":8' "$out/stdout"
else
  rg -q '^PASS recovered source/' "$out/stdout"
  test -s "$out/raw/source-certificate.gpvec"
  test -s "$out/raw/probe.txt"
fi
echo "Stage completed at correctness scope: $out"
