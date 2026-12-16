#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=undefined -fno-sanitize-recover=all check.cpp -o "$tmp/check"
pids=""
for i in 0 1 2 3 4
do
    "$tmp/check" "$i" > "$tmp/$i" &
    pids="$pids $!"
done
for pid in $pids
do
    wait "$pid"
done
cat "$tmp/0" "$tmp/1" "$tmp/2" "$tmp/3" "$tmp/4" > "$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
