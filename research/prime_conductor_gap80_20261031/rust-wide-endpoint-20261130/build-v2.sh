#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-wide-endpoint-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/wide-cofactor-runs/build-$label"
bash "$study/gate-v2.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
python3 "$study/materialize-backend-v2.py" > "$out/materialize.stdout" 2> "$out/materialize.stderr"
test ! -s "$out/materialize.stderr"
sha256sum -c /workspace/recovery-tools/wide-backend-f13-v2/SHA256SUMS > "$out/frozen-backend-check.txt"
cp /workspace/recovery-tools/wide-backend-f13-v2/SHA256SUMS "$out/backend-source.sha256"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH CARGO_HOME=/workspace/recovery-tools/cargo-home
export CONDUCTOR_BENCH_SOURCE_ROOT=/workspace/recovery-tools/wide-backend-f13-v2
export CONDUCTOR_BENCH_SNAPSHOT="/workspace/recovery-tools/wide-bench-generated-$label"
export CARGO_TARGET_DIR="/workspace/recovery-tools/conductor-wide-target-$label"
test ! -e "$CARGO_TARGET_DIR" && test ! -e "$CONDUCTOR_BENCH_SNAPSHOT"
rustc --version > "$out/rustc-version.txt"
cargo --version > "$out/cargo-version.txt"
ulimit -v 4194304
cmd=(timeout --kill-after=5s 300s cargo build --release --locked --offline --manifest-path "$study/Cargo.toml")
printf '%q ' "${cmd[@]}" > "$out/command.txt";printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/build.exit"
test "$status" = 0
sha256sum "$CARGO_TARGET_DIR/release/conductor-wide-endpoint-bench" > "$out/binary.sha256"
sha256sum "$CONDUCTOR_BENCH_SNAPSHOT/"*.rs > "$out/generated.sha256"
