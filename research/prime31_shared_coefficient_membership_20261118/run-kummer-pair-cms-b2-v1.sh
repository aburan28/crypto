#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: $0 <source-commit>" >&2
  exit 2
fi

source_commit=$1
repo_root=$(git rev-parse --show-toplevel)
research_root="$repo_root/research/prime31_shared_coefficient_membership_20261118"
runner="$research_root/cms-runner/target/release/prime31-pair-cms-runner"
verifier="$research_root/native/target/release/prime31_pair_verify"
result_dir="$research_root/results/kummer-pair-incremental-git-only-20261130/b2-cms"
time_bin=/workspace/.prime31-tools/bin/time
expected_runner_sha256=5597869f19f489fd13dfcb902852a77845888c59278ceef21c69b9a02ef6fc28

if [[ $(git -C "$repo_root" rev-parse HEAD) != "$source_commit" ]]; then
  echo "HEAD does not match source commit" >&2
  exit 1
fi
if [[ $(git -C "$repo_root" rev-parse '@{u}') != "$source_commit" ]]; then
  echo "upstream branch does not match source commit" >&2
  exit 1
fi
if ! git -C "$repo_root" diff --quiet -- \
  "$research_root/cms-runner" \
  "$research_root/native" \
  "$research_root/PROTOCOL_KUMMER_PAIR_INCREMENTAL_SAT_20261130.md" \
  "$research_root/protocol-kummer-pair-incremental-sat-v1.json" \
  "$research_root/kummer-pair-incremental-seeds-v1.json"; then
  echo "candidate, verifier, or protocol has uncommitted changes" >&2
  exit 1
fi
if [[ ! -x "$runner" ]]; then
  echo "frozen CryptoMiniSat runner is absent" >&2
  exit 1
fi
if [[ $(sha256sum "$runner" | cut -d' ' -f1) != "$expected_runner_sha256" ]]; then
  echo "CryptoMiniSat runner digest mismatch" >&2
  exit 1
fi

if ! CHECKPOINT_SKIP='user requested Git-only custody; no S3 checkpoint for this Prime31 continuation' \
  "$repo_root/scripts/checkpoint.sh" gate; then
  echo "checkpoint: continuing under the user's explicit Git-only/no-S3 instruction; source and protocol are pushed" >&2
fi

RUSTUP_HOME=/workspace/.rustup-prime31 \
CARGO_HOME=/workspace/.cargo-prime31 \
RUSTUP_TOOLCHAIN=1.99.1-x86_64-unknown-linux-gnu \
  /workspace/.cargo-prime31/bin/cargo build \
  --release --locked \
  --manifest-path "$research_root/native/Cargo.toml" \
  --bin prime31_pair_verify

mkdir -p "$result_dir"
ulimit -Sv 8388608

for arm in incremental-forward incremental-reverse fresh-assumptions fresh-units; do
  report="$result_dir/${arm}.json"
  verification="$result_dir/${arm}-verification.json"
  "$time_bin" -v -o "$result_dir/${arm}.time.txt" \
    "$runner" 2 "$arm" "$report" 180 100000000 "$source_commit"
  "$time_bin" -v -o "$result_dir/${arm}-verification.time.txt" \
    "$verifier" "$report" "$verification" "$source_commit"
done
