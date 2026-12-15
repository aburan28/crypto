#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -march=native -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=signed-integer-overflow -fno-sanitize-recover=all check.cpp -lgmpxx -lgmp -o "$tmp/check"
"$tmp/check" >"$tmp/output"
pids=""
for i in 0 1 2 3
do
    "$tmp/check" "$i" >"$tmp/$i" &
    pids="$pids $!"
done
fail=0
for pid in $pids
do
    wait "$pid" || fail=1
done
test "$fail" = 0
cat "$tmp"/[0-3] >>"$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
