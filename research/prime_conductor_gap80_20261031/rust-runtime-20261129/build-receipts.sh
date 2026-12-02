#!/bin/bash
# Build only; do not execute the scientific receipt/checker pipeline here.
set -eu
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/receipt-release-target
export CARGO_BUILD_JOBS=1
cargo build --release --locked --manifest-path research/prime_conductor_gap80_20261031/rust-cm40-20261129/Cargo.toml
