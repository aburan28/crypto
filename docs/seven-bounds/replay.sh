#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in bounds audit direct
do
    "${CXX:-g++}" -std=c++17 -Wall -Wextra -pedantic -O3 -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$tmp/$name"
    "$tmp/$name" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
done
cat "$tmp/bounds.txt" "$tmp/audit.txt" "$tmp/direct.txt"
