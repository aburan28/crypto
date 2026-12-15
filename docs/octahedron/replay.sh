#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
    -fsanitize=signed-integer-overflow -fno-sanitize-recover=all check.cpp -o "$tmp/check"
pids=""
for batch in "13 14" "6 1 2 3 4" "10 5 7" "12 11 8 9"
do
    (
        for i in $batch
        do
            "$tmp/check" "$i" > "$tmp/$i"
        done
    ) &
    pids="$pids $!"
done
for p in $pids
do
    wait "$p"
done
for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14
do
    cat "$tmp/$i"
done > "$tmp/output"
cat "$tmp/output"
diff -u check.txt "$tmp/output"
