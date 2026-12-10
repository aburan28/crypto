#!/bin/sh
# Build only the retained independent-consumer auditor programs.
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_filebacked_20261209
test "$(cat "$s/raw/gnu-original.exit")" = 0
test "$(cat "$s/raw/gnu-pairgraph.exit")" = 0
test ! -e "$s/raw/gnu-audit-build.exit"
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/gnu-audit-build-preflight.stdout"
export CARGO_TARGET_DIR=/workspace/relation-build-20261209
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RUST_TEST_THREADS=1
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/audit/Cargo.toml" -j1 > "$s/raw/gnu-audit-build.stdout" 2> "$s/raw/gnu-audit-build.stderr"
relation_audit_build_exit=$?
set -e
printf '%s\n' "$relation_audit_build_exit" > "$s/raw/gnu-audit-build.exit"
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/gnu-audit-build-postflight.stdout"
test "$relation_audit_build_exit" -eq 0
