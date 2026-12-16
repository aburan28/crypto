#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -std=c++17 -Wall -Wextra -pedantic -O2 -fsanitize=undefined -fno-sanitize-recover=all check.cpp -o "$tmp/check"
"$tmp/check" > "$tmp/out"
diff -u results.txt "$tmp/out"
cat "$tmp/out"
