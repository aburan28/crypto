#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: $0 FRESH_OUTPUT_DIRECTORY" >&2
  exit 2
fi
if [[ "${KEY+x}" == x ]]; then
  echo "refusing KEY-bearing environment" >&2
  exit 2
fi

output=$1
if [[ -e "$output" ]]; then
  echo "refusing existing output: $output" >&2
  exit 2
fi
mkdir -p "$output"

cargo run --release --locked --offline --bin k163-degree45641-preflight -- \
  >"$output/preflight.json" 2>"$output/preflight.stderr"
cargo run --release --locked --offline --bin k163-degree45641-preflight -- --forward-dual \
  >"$output/forward-dual.json" 2>"$output/forward-dual.stderr"
cargo run --release --locked --offline --bin k163-degree45641-check -- \
  --self-test "$output/forward-dual.json" >"$output/check.stdout" 2>"$output/check.stderr"

sha256sum \
  ../../../src/cryptanalysis/k163_isogeny_admission.rs \
  ../../../src/bin/k163_isogeny_preflight.rs \
  Cargo.toml Cargo.lock src/main.rs src/bin/k163-degree45641-check.rs \
  "$output/preflight.json" "$output/forward-dual.json" \
  >"$output/manifest.sha256"
