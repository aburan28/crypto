#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=signed-integer-overflow -fno-sanitize-recover=all check.cpp -o "$tmp/check"
"$tmp/check" > "$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
