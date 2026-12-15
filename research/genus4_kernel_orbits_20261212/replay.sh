#!/bin/sh
# Build and replay without external crates. Both tables are generated
# in a new directory and compared in full, including actual coordinates.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/results.txt" "$out/trace.tsv" "$out/dual.tsv" && rmdir "$out"' EXIT
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" "$out" > "$out/results.txt"
for file in trace.tsv dual.tsv results.txt; do
    diff -u "$file" "$out/$file"
done
cat "$out/results.txt"
