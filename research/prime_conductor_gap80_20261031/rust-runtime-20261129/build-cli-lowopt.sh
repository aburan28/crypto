#!/bin/bash
# Build-only fallback. Explicitly different from the standard release image.
set -eu
study=research/prime_conductor_gap80_20261031/rust-runtime-20261129
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/actual-ecbench-target
export CARGO_BUILD_JOBS=1
ulimit -v 14680064
set +e
timeout --kill-after=5s 900s cargo build --release --locked --bin ecbench \
 --config 'profile.release.package.crypto.opt-level=1' \
 --config 'profile.release.package.crypto.codegen-units=256' \
 > "$study/cli-build-d.stdout" 2> "$study/cli-build-d.stderr"
lowopt_build_status=$?
set -e
printf '%s\n' "$lowopt_build_status" > "$study/cli-build-d.exit"
exit "$lowopt_build_status"
