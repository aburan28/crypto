#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_production_20261209
test ! -e "$s/raw/audit-build-v2.exit"
export CARGO_TARGET_DIR=/workspace/relation-heap-checker-build-20261209
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RUST_TEST_THREADS=1
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/audit/Cargo.toml" > "$s/raw/audit-build-v2.stdout" 2> "$s/raw/audit-build-v2.stderr"
relation_heap_audit_exit=$?
set -e
printf '%s\n' "$relation_heap_audit_exit" > "$s/raw/audit-build-v2.exit"
test "$relation_heap_audit_exit" -eq 0
