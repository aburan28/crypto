#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in minors diagonal seeds
do
    "${CXX:-g++}" -std=c++17 -Wall -Wextra -pedantic -O3 -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$tmp/$name"
    echo "$name" >> "$tmp/out"
    "$tmp/$name" >> "$tmp/out"
done
diff -u results.txt "$tmp/out"
cat "$tmp/out"
