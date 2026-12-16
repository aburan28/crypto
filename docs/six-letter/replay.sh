#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in classify audit
do
    "${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -pedantic -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$tmp/$name"
    "$tmp/$name" > "$tmp/$name.out"
    grep '|' "$tmp/$name.out" | sort > "$tmp/$name.pairs"
done
diff -u "$tmp/classify.pairs" "$tmp/audit.pairs"
diff -u patterns.txt "$tmp/audit.out"
head -1 "$tmp/classify.out"
tail -1 "$tmp/classify.out"
tail -1 "$tmp/audit.out"
