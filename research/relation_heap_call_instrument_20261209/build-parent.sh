#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_call_instrument_20261209
test ! -e "$s/raw/parent-build.exit"
export CARGO_TARGET_DIR=/workspace/relation-heap-call-parent-build-20261209
export CARGO_BUILD_JOBS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RUST_TEST_THREADS=1
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path "$s/Cargo.toml" --bins -- --test-threads=1 > "$s/raw/parent-unit.stdout" 2> "$s/raw/parent-unit.stderr"
relation_heap_call_test_exit=$?
set -e
printf '%s\n' "$relation_heap_call_test_exit" > "$s/raw/parent-unit.exit"
test "$relation_heap_call_test_exit" -eq 0
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 120 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/Cargo.toml" --bins > "$s/raw/parent-build.stdout" 2> "$s/raw/parent-build.stderr"
relation_heap_call_build_exit=$?
set -e
printf '%s\n' "$relation_heap_call_build_exit" > "$s/raw/parent-build.exit"
test "$relation_heap_call_build_exit" -eq 0
