#!/bin/sh
# Offline replay. All four inputs are digest-pinned exports of #7952 and #7965.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/results.txt" "$out/classes.tsv" "$out/subgroups.tsv" "$out/transfers.tsv" "$out/example.tsv" && rmdir "$out"' EXIT
sha256sum -c fixtures.sha256
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" "$out" > "$out/results.txt"
for f in results.txt classes.tsv subgroups.tsv transfers.tsv example.tsv; do
    diff -u "$f" "$out/$f"
done
cat "$out/results.txt"
