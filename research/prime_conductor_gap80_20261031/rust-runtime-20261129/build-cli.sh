#!/bin/bash
# Build only: this does not execute a curve, checker, constructor or solver.
set -eu
study=research/prime_conductor_gap80_20261031/rust-runtime-20261129
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/actual-ecbench-target
export CARGO_BUILD_JOBS=1
ulimit -v 14680064
set +e
timeout --signal=INT --kill-after=5s 900s cargo build --release --locked --bin ecbench > "$study/cli-build.stdout" 2> "$study/cli-build.stderr"
status=$?
set -e
printf '%s\n' "$status" > "$study/cli-build.exit"
exit "$status"
