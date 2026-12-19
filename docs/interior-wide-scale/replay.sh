#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for kernel in window check
do
    "${CXX:-g++}" -O3 -march=native -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
        -fsanitize=signed-integer-overflow -fno-sanitize-recover=all "$kernel.cpp" -o "$tmp/$kernel"
done
"${CXX:-g++}" -O2 -std=c++17 -Wall -Wextra -pedantic audit.cpp -lgmpxx -lgmp -o "$tmp/audit"
"$tmp/audit" >"$tmp/output"
"$tmp/window" >>"$tmp/output"
"$tmp/check" >>"$tmp/output"
export tmp
printf '%s\n' 0 1 2 3 7 6 5 4 | xargs -P4 -n1 sh -c '"$tmp/window" "$1" >"$tmp/w$1"' run
printf '%s\n' 8 9 10 2 7 4 1 5 6 3 0 | xargs -P4 -n1 sh -c '"$tmp/check" "$1" >"$tmp/s$1"' run
cat "$tmp"/w[0-7] "$tmp"/s[0-9] "$tmp"/s10 >>"$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
