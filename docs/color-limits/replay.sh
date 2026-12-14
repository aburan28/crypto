#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in limits direct maxima
do
    "${CXX:-g++}" -std=c++17 -Wall -Wextra -pedantic -O3 -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -lgmpxx -lgmp -o "$tmp/$name"
done
while read -r k p h b c d
do
    echo "$k $p $h $b $c $d"
    "$tmp/limits" "$k" "$p" "$h" "$b" "$c" "$d"
done < cases.txt > "$tmp/examples.txt"
diff -u examples.txt "$tmp/examples.txt"
for name in direct maxima
do
    "$tmp/$name" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
done
echo "Matched examples, direct checks and sharp maxima."
