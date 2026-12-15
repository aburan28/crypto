#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=signed-integer-overflow -fno-sanitize-recover=all check.cpp -o "$tmp/check"
pids=""
for i in 145 147 148
do
    "$tmp/check" "$i" > "$tmp/$i" &
    pids="$pids $!"
done
for pid in $pids
do
    wait "$pid"
done
cat "$tmp/145" "$tmp/147" "$tmp/148" > "$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
