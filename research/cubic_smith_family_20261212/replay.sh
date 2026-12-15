#!/bin/sh
# Run from the study directory with a stable rustc in PATH.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/family.tsv" "$out/witness.txt" && rmdir "$out"' EXIT
rustc --version
rustc --edition=2021 -D warnings -C overflow-checks=yes -O --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -C overflow-checks=yes -O main.rs -o "$out/check"
"$out/check" >"$out/family.tsv" 2>"$out/witness.txt" || {
    cat "$out/witness.txt" >&2
    exit 1
}
diff -u family.tsv "$out/family.tsv"
diff -u witness.txt "$out/witness.txt"
echo "The census and the divisor witness both match."
