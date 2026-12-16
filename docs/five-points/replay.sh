#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in check patterns
do
    "${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -lgmpxx -lgmp -o "$tmp/$name"
    "$tmp/$name"
done > "$tmp/check.txt"
diff -u check.txt "$tmp/check.txt"
cat "$tmp/check.txt"
