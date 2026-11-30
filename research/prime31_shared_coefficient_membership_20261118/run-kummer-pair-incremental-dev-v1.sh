#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "usage: $0 <development-B> <source-commit>" >&2
  exit 2
fi

base_size=$1
source_commit=$2
case "$base_size" in
  2|3|4|6|8) ;;
  *) echo "development B must be one of 2,3,4,6,8" >&2; exit 2 ;;
esac

repo_root=$(git rev-parse --show-toplevel)
native_dir="$repo_root/research/prime31_shared_coefficient_membership_20261118/native"
result_dir="$repo_root/research/prime31_shared_coefficient_membership_20261118/results/kummer-pair-incremental-git-only-20261130/b${base_size}"
runner="$native_dir/target/release/prime31_pair_incremental"
verifier="$native_dir/target/release/prime31_pair_verify"
time_bin=/workspace/.prime31-tools/bin/time

if [[ $(git -C "$repo_root" rev-parse HEAD) != "$source_commit" ]]; then
  echo "HEAD does not match source commit" >&2
  exit 1
fi
if [[ $(git -C "$repo_root" rev-parse '@{u}') != "$source_commit" ]]; then
  echo "upstream branch does not match source commit" >&2
  exit 1
fi
if ! git -C "$repo_root" diff --quiet -- \
  src/cryptanalysis/sat.rs \
  research/prime31_shared_coefficient_membership_20261118/native \
  research/prime31_shared_coefficient_membership_20261118/PROTOCOL_KUMMER_PAIR_INCREMENTAL_SAT_20261130.md \
  research/prime31_shared_coefficient_membership_20261118/protocol-kummer-pair-incremental-sat-v1.json \
  research/prime31_shared_coefficient_membership_20261118/kummer-pair-incremental-seeds-v1.json; then
  echo "candidate source or protocol has uncommitted changes" >&2
  exit 1
fi

if ! CHECKPOINT_SKIP='user requested Git-only custody; no S3 checkpoint for this Prime31 continuation' \
  "$repo_root/scripts/checkpoint.sh" gate; then
  echo "checkpoint: continuing under the user's explicit Git-only/no-S3 instruction; source and protocol are pushed" >&2
fi

mkdir -p "$result_dir"
RUSTUP_HOME=/workspace/.rustup-prime31 \
CARGO_HOME=/workspace/.cargo-prime31 \
RUSTUP_TOOLCHAIN=1.99.1-x86_64-unknown-linux-gnu \
  /workspace/.cargo-prime31/bin/cargo build \
  --release \
  --locked \
  --manifest-path "$native_dir/Cargo.toml" \
  --bin prime31_pair_incremental \
  --bin prime31_pair_verify

ulimit -Sv 8388608

for arm in incremental-forward incremental-reverse fresh-assumptions fresh-units; do
  report="$result_dir/${arm}.json"
  verification="$result_dir/${arm}-verification.json"
  "$time_bin" -v -o "$result_dir/${arm}.time.txt" \
    "$runner" "$base_size" "$arm" "$report" 180 100000000 "$source_commit"
  "$time_bin" -v -o "$result_dir/${arm}-verification.time.txt" \
    "$verifier" "$report" "$verification" "$source_commit"
done
