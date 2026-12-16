#!/bin/sh
# Offline replay with five pinned inputs and four byte comparisons.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/results.txt" "$out/fields.tsv" "$out/subgroups.tsv" "$out/examples.tsv" && rmdir "$out"' EXIT
sha256sum -c fixtures.sha256
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" "$out" > "$out/results.txt"
for f in results.txt fields.tsv subgroups.tsv examples.tsv; do
    diff -u "$f" "$out/$f"
done
cat "$out/results.txt"
