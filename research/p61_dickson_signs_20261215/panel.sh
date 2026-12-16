#!/usr/bin/env bash
# Frozen sample counts only. Both implementations must emit the same bytes.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
echo 'fe1d67b3e9f0561d80c69a2a77ba56a7d31a4200c29e600c41330c43ada0196b  FROZEN' | sha256sum -c - >&2
sha256sum -c FROZEN >&2
rustc --edition=2021 -D warnings -C overflow-checks=yes seed.rs -o "$work/extract"
"$work/extract" | cmp seeds.hex -
sed -e '/^use std::collections::HashSet;/d' -e '/^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$work/one.rs"
cat affine.rs >> "$work/one.rs"
sed '/^int main(/,$d' ../p61_dickson_multiplicity_20261215/quadratic.cpp > "$work/two.cpp"
cat jacobian.cpp >> "$work/two.cpp"
rustc --edition=2021 -O -D warnings -A dead-code -C overflow-checks=yes "$work/one.rs" -o "$work/one"
g++ -std=c++20 -O3 -Wall -Wextra -Werror "$work/two.cpp" -lcrypto -o "$work/two"
for version in one two; do
    (ulimit -v 2097152; timeout 180 "$work/$version") > "$work/$version.csv"
    sha256sum "$work/$version.csv" >&2
done
cmp "$work/one.csv" "$work/two.csv"
cat "$work/one.csv"
