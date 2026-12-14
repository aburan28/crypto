#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O2 -std=c++17 -Wall -Wextra -pedantic \
    -fsanitize=undefined -fno-sanitize-recover=all check.cpp -lgmpxx -lgmp -o "$tmp/check"
"$tmp/check" > "$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
