#!/bin/sh
# Offline. The fixture is the exact published output of #7960.
set -eu
if [ "$#" -ne 0 ] && [ "$#" -ne 2 ]; then echo 'Usage: sh replay.sh [degree hex_code]' >&2; exit 1; fi
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/results.txt" "$out/orbits.tsv" "$out/extension.tsv" && rmdir "$out"' EXIT
sha256sum -c fixtures.sha256
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" "$out" "$@" > "$out/results.txt"
for f in results.txt orbits.tsv extension.tsv; do diff -u "$f" "$out/$f"; done
cat "$out/results.txt"
