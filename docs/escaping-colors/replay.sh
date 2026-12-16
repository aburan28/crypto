#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in patterns occupancy samples
do
    "${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$tmp/$name"
    "$tmp/$name" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
    cat "$tmp/$name.txt"
done
