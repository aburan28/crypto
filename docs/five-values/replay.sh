#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=signed-integer-overflow -fno-sanitize-recover=all check.cpp -o "$tmp/check"
pids=""
for i in 0 1 2 3 4 5
do
    "$tmp/check" "$i" > "$tmp/$i" &
    pids="$pids $!"
done
for p in $pids
do
    wait "$p"
done
cat "$tmp"/[0-5] > "$tmp/output"
diff -u check.txt "$tmp/output"
cat "$tmp/output"
