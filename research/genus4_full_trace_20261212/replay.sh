#!/bin/sh
# Rebuild from this directory with stable Rust. An optional NEW output
# filename keeps the complete two-map table for further inspection.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/actual" "$out/table.tsv" "$out/digest" && rmdir "$out"' EXIT
table=${1:-"$out/table.tsv"}
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" "$table" > "$out/actual"
diff -u results.txt "$out/actual"
sha256sum < "$table" | cut -d ' ' -f1 > "$out/digest"
diff -u tables.sha256 "$out/digest"
echo "Summary and SHA-256 match for both full tables."
