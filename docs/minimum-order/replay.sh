#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/census" "$tmp/audit" "$tmp/first" "$tmp/second" "$tmp/report"; rmdir "$tmp"' EXIT
for name in census audit
do
    "${CXX:-g++}" -std=c++17 -O2 -Wall -Wextra -pedantic -fsanitize=undefined -fno-sanitize-recover=all "$name.cpp" -o "$tmp/$name"
done
"$tmp/census" > "$tmp/report"
diff -u results.txt "$tmp/report"
"$tmp/census" raw > "$tmp/first"
"$tmp/audit" > "$tmp/second"
diff -u "$tmp/first" "$tmp/second"
test "$(wc -l < "$tmp/first")" -eq 106
cat "$tmp/report"
echo "Both witness lists agree on all 106 entries."
