#!/usr/bin/env bash
# Reuse the same parser, profile pricer and regression tests as #7954.
set -euo pipefail
dir=${1:?pass a build directory}
mkdir -p "$dir"
sed '/^fn main()/,/^#\[cfg(test)\]/{ /^#\[cfg(test)\]/!d; }' \
    ../smoothness_k3_exchanges_20261212/exchange.rs > "$dir/prelude.rs"
cat "$dir/prelude.rs" closure.rs > "$dir/combined.rs"
build=(rustc --edition=2021 -C overflow-checks=yes -O -A dead_code)
"${build[@]}" --test "$dir/combined.rs" -o "$dir/tests"
"$dir/tests"
"${build[@]}" "$dir/combined.rs" -o "$dir/closure"
