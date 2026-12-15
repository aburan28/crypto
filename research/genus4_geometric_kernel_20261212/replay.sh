#!/bin/sh
# Native replay. The optional Lean proof replay is in check-lean.sh.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/check" "$out/tests" "$out/actual" && rmdir "$out"' EXIT
rustc --version
rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
"$out/check" > "$out/actual"
diff -u results.txt "$out/actual"
cat "$out/actual"
