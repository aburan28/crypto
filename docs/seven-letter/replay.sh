#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in search audit partitions refine
do
    "${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -pedantic -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$tmp/$name"
done
"$tmp/search" > "$tmp/list"
"$tmp/audit" > "$tmp/check"
sort "$tmp/list" > "$tmp/sorted"
sort "$tmp/check" > "$tmp/other"
diff -u "$tmp/sorted" "$tmp/other"
"$tmp/partitions" < "$tmp/list" > "$tmp/stats"
"$tmp/refine" < "$tmp/list" > "$tmp/verify" 2> "$tmp/examples"
grep "^peak " "$tmp/examples" > "$tmp/peaks"
grep "^integer " "$tmp/examples" > "$tmp/ints"
diff -u integers.txt "$tmp/ints"
diff -u "$tmp/stats" "$tmp/verify"
paste "$tmp/stats" "$tmp/list" > "$tmp/full"
diff -u patterns.tsv "$tmp/full"
diff -u maxima.txt "$tmp/peaks"
