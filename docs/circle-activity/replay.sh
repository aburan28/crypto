#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
: >"$tmp/output"
for mode in AXIS LOOP
do
    "${CXX:-g++}" -O3 -march=native -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
        -fsanitize=signed-integer-overflow -fno-sanitize-recover=all "-D$mode" check.cpp -o "$tmp/check"
    echo "$mode" >>"$tmp/output"
    "$tmp/check" >>"$tmp/output"
    pids=""
    for i in 0 1
    do
        for k in 1 2
        do
            (
                "$tmp/check" "$i" "$((3*(k-1)))" >"$tmp/$i-$((3*(k-1)))"
                "$tmp/check" "$i" "$k" >"$tmp/$i-$k"
            ) &
            pids="$pids $!"
        done
    done
    fail=0
    for pid in $pids
    do
        wait "$pid" || fail=1
    done
    test "$fail" = 0
    cat "$tmp"/[01]-[0-3] >>"$tmp/output"
done
cat "$tmp/output"
diff -u check.txt "$tmp/output"
