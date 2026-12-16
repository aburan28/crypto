#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
    "${CXX:-g++}" -std=c++17 -Wall -Wextra -pedantic -O3 -fsanitize=undefined -fno-sanitize-recover=all "$@"
}
compile generate.cpp -o "$tmp/generate"
"$tmp/generate" < patterns.tsv > "$tmp/table"
diff -u coeff.txt "$tmp/table"
compile count.cpp -lgmpxx -lgmp -o "$tmp/count"
"$tmp/count" < groups.txt > "$tmp/computed"
diff -u results.txt "$tmp/computed"
compile direct.cpp -o "$tmp/direct"
"$tmp/direct" > "$tmp/observed"
diff -u "$tmp/computed" "$tmp/observed"
wc -l < "$tmp/observed"
