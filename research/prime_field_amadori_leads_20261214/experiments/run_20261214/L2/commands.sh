#!/bin/sh
# Exact commands used for EXP-AMO-L2 toy exactness run (2026-12-14 UTC).
set -e
cd /Volumes/SSD990-2/amadori-runs/L2
export CARGO_TARGET_DIR=/Volumes/SSD990-2/amadori-runs/L2/target
export TMPDIR=/Volumes/SSD990-2/llm/tmp/opencode/tmp
cargo test --release                       # 5 unit tests (SHA-256, SplitMix order, group law, membership planted zero-sum, quartic coeffs)
shasum -a 256 Cargo.toml src/main.rs src/arith.rs src/l2.rs \
  /Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L2-PROTOCOL.md \
  /Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/EXPERIMENTS.md \
  /Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json > out/SHA256SUMS_pre_run.txt
cargo run --release | tee out/final_run_stdout.txt   # writes out/l2_raw.json
shasum -a 256 out/l2_raw.json > out/l2_raw.sha256
