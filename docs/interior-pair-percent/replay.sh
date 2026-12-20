#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for file in check audit; do
    "${CXX:-g++}" -O2 -std=c++17 -Wall -Wextra -pedantic \
        -fsanitize=undefined -fno-sanitize-recover=all "$file.cpp" -lgmpxx -lgmp -o "$tmp/$file"
    "$tmp/$file" >>"$tmp/output"
done
python3 verify.py >>"$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
