#!/bin/sh
# Offline replay. The fixtures are exact exports of PRs #7952 and #7956.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/results.txt" "$out/witness.tsv" && rmdir "$out"' EXIT
sha256sum -c fixtures.sha256
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" "$out/witness.tsv" > "$out/results.txt"
diff -u witness.tsv "$out/witness.tsv"
diff -u results.txt "$out/results.txt"
cat "$out/results.txt"
