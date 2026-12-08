#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 1 ]; then
  echo "usage: $0 NEW_ABSOLUTE_BUILD_DIRECTORY" >&2
  exit 2
fi
task_root=$1
case "$task_root" in /*) ;; *) echo 'build directory must be absolute' >&2; exit 2;; esac
if [ -e "$task_root" ]; then echo 'build directory already exists' >&2; exit 2; fi
task_script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
task_commit=788cf523066f6d2f53445d438d8d4f684cd82fe1
mkdir -p "$task_root/source" "$task_root/target"
printf '%s\n' "$task_commit" > "$task_root/commit.txt"
git archive "$task_commit" Cargo.toml Cargo.lock src crates isogeny_algos tools/factor-base tools/volcano-cli tools/generalized-rootfinder/src research/pencil_large_prime_20261029 research/five_leads_e2e_20261019/native research/k163_degree45641_admission_20261130/standalone/evidence/forward-dual.json | tar -x -C "$task_root/source"
mapfile -t task_inputs < "$task_script_dir/additional-inputs.txt"
git archive "$task_commit" -- "${task_inputs[@]}" | tar -x -C "$task_root/source"
sha256sum "$task_root/source/Cargo.toml" "$task_root/source/Cargo.lock" "$task_root/source/src/cryptanalysis/f4_fp/split_domain/mod.rs" > "$task_root/source-hashes.txt"
rustc --version --verbose > "$task_root/rust-version.txt"
CARGO_TARGET_DIR="$task_root/target" cargo metadata --manifest-path "$task_root/source/Cargo.toml" --offline --locked --no-deps --format-version 1 > "$task_root/metadata.json" 2> "$task_root/metadata.log"
ulimit -v 10485760
set +e
CARGO_TARGET_DIR="$task_root/target" CARGO_BUILD_JOBS=1 timeout 900s nice -n 19 ionice -c 3 cargo build --manifest-path "$task_root/source/Cargo.toml" --offline --locked --lib --release --no-default-features > "$task_root/build.log" 2>&1
task_status=$?
set -e
printf '%s\n' "$task_status" > "$task_root/exit-status.txt"
exit "$task_status"
