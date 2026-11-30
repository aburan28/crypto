#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact-endpoint-runs/build-$label";bash "$study/gate-v4.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
python3 - <<'PREFIX' > "$out/source-parity.txt"
from pathlib import Path
s=Path('research/prime_conductor_gap80_20261031');o=s/'rust-compact-endpoints-20261130';p=s/'rust-compact-point-20261130/parser-v2'
for n in ['build.rs','ic.rs','wide.rs','miller_core.rs','compact_api.rs','compact_qualify.rs']:assert (o/n).read_bytes()==(p/n).read_bytes(),n
assert (o/'harness-v4.rs').read_bytes()==(p/'harness.rs').read_bytes()+b'\ninclude!("endpoint_api-v4.rs");\n'
old=(o/'endpoint_api-v3.rs').read_bytes().split(b'pub fn compact_benchmark(')[0]
new=(o/'endpoint_api-v4.rs').read_bytes().split(b'pub fn compact_benchmark(')[0]
assert old==new,'cold solver/scalar/point arithmetic prefix changed'
print('Qualified arithmetic/API and cold solver/scalar prefixes unchanged; whole-round restart wrapper added.')
PREFIX
python3 "$study/materialize-backend-v3.py" > "$out/materialize.stdout" 2> "$out/materialize.stderr";test ! -s "$out/materialize.stderr"
sha256sum -c /workspace/recovery-tools/wide-backend-f13-v3/SHA256SUMS > "$out/backend-check.txt"
cp /workspace/recovery-tools/wide-backend-f13-v3/SHA256SUMS "$out/backend-source.sha256"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH CARGO_HOME=/workspace/recovery-tools/cargo-home CONDUCTOR_BENCH_SOURCE_ROOT=/workspace/recovery-tools/wide-backend-f13-v3
export CONDUCTOR_BENCH_SNAPSHOT="/workspace/recovery-tools/compact-endpoint-generated-$label" CARGO_TARGET_DIR="/workspace/recovery-tools/compact-endpoint-target-$label"
test ! -e "$CONDUCTOR_BENCH_SNAPSHOT";test ! -e "$CARGO_TARGET_DIR"
rustc --version > "$out/rustc-version.txt";cargo --version > "$out/cargo-version.txt"
ulimit -v 4194304
cmd=(timeout --kill-after=5s 300s cargo build --release --locked --offline --manifest-path "$study/resumable-v4/Cargo.toml")
printf '%q ' "${cmd[@]}" > "$out/command.txt";printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr";status=$?
set -e
printf '%s\n' "$status" > "$out/build.exit";test "$status" = 0
sha256sum "$CARGO_TARGET_DIR/release/conductor-compact-endpoint-bench" > "$out/binary.sha256"
sha256sum "$CONDUCTOR_BENCH_SNAPSHOT/"*.rs > "$out/generated.sha256"
