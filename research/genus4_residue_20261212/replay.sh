#!/bin/sh
# Compile both fixed fields from the same native source.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/actual" && rmdir "$out"' EXIT
rustc --version
for q in 11 41
do
    echo "Checking q=$q"
    rustc --edition=2021 --cfg "p$q" -D warnings -C overflow-checks=yes -O --test main.rs -o "$out/tests"
    "$out/tests"
    rustc --edition=2021 --cfg "p$q" -D warnings -C overflow-checks=yes -O main.rs -o "$out/check"
    "$out/check" >"$out/actual"
    diff -u "witness-$q.txt" "$out/actual"
done
rustc --edition=2021 -D warnings -C overflow-checks=yes verify.rs -o "$out/check"
"$out/check"
echo "Both residue witnesses match."
