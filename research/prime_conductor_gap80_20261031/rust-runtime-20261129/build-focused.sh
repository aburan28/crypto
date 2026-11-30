#!/bin/bash
# Build-only alternative; actual constructor/math source is included unchanged.
set -eu
study=research/prime_conductor_gap80_20261031/rust-runtime-20261129
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/focused-conductor-target
export CARGO_BUILD_JOBS=1
ulimit -v 8388608
set +e
timeout --kill-after=5s 180s cargo build --release --manifest-path "$study/focused/Cargo.toml" > "$study/focused-build.stdout" 2> "$study/focused-build.stderr"
focused_build_status=$?
set -e
printf '%s\n' "$focused_build_status" > "$study/focused-build.exit"
exit "$focused_build_status"
