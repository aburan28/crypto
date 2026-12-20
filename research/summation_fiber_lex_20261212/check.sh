#!/usr/bin/env bash
# Standalone correctness check. The solver and all verification code are Rust.
set -euo pipefail
cd "$(dirname "$0")/../.."
study=research/summation_fiber_lex_20261212
old=research/summation_split_scaling_20261208
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
sha256sum --check --quiet --strict "$old/replay-inputs.sha256"
sha256sum --check --quiet --strict "$old/source-scaled.sha256"
flags=(--edition=2021 -C opt-level=2 -C overflow-checks=yes -D warnings)
rustc "${flags[@]}" "$old/extract_helpers.rs" -o "$work/extract"
"$work/extract" > "$work/helpers.rs"
(cd "$work" && sha256sum --check --quiet --strict -) <<'HASH'
9786e0352dd1c041a5fd25384d85fb2c6e68f14f6965a4c937998ed11d7d1949  helpers.rs
HASH
rustc "${flags[@]}" --crate-name crypto_lib --crate-type rlib "$work/helpers.rs" -o "$work/libcrypto_lib.rlib"
rustc "${flags[@]}" "$study/check.rs" --extern "crypto_lib=$work/libcrypto_lib.rlib" -o "$work/check"
(ulimit -v 524288 && nice -n 19 timeout 120s "$work/check")
