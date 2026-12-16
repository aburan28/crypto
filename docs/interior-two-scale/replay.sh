#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export tmp
"${CXX:-g++}" -O2 -std=c++17 -Wall -Wextra -pedantic audit.cpp -lgmpxx -lgmp -o "$tmp/audit"
"$tmp/audit" >"$tmp/output"
"${CXX:-g++}" -O2 -std=c++17 -Wall -Wextra -pedantic -fsanitize=undefined -fno-sanitize-recover=all sparse.cpp -lgmpxx -lgmp -o "$tmp/sparse"
"$tmp/sparse" >>"$tmp/output"
python3 verify.py >>"$tmp/output"
for kernel in anchor center sharp window check
do
    "${CXX:-g++}" -O3 -march=native -std=c++17 -Wall -Wextra -pedantic -ffp-contract=off \
        -fsanitize=signed-integer-overflow -fno-sanitize-recover=all "$kernel.cpp" -o "$tmp/$kernel"
    echo "$kernel" >>"$tmp/output"
    "$tmp/$kernel" >>"$tmp/output"
    export kernel
    if test "$kernel" = check; then
        printf '%s\n' 8 9 10 2 7 4 1 5 6 3 0 | xargs -P4 -n1 sh -c '"$tmp/check" "$1" >"$tmp/check$1" 2>"$tmp/local$1" || { cat "$tmp/local$1" >&2; exit 1; }' run
        for job in 0 1 2 3 4 5 6 7 8 9 10
        do
            grep -qx 'local 0' "$tmp/local$job"
        done
        cat "$tmp"/check[0-9] "$tmp/check10" >>"$tmp/output"
    else
        printf '%s\n' 0 1 2 3 4 5 6 7 | xargs -P4 -n1 sh -c '"$tmp/$kernel" "$1" >"$tmp/$kernel$1"' run
        cat "$tmp/$kernel"[0-7] >>"$tmp/output"
    fi
done
cat "$tmp/output"
diff -u check.txt "$tmp/output"
