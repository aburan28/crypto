#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=undefined -fno-sanitize-recover=all check.cpp -o "$tmp/check"
for i in 145 147 148
do
    "$tmp/check" "$i"
done > "$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
