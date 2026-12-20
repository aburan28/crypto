#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export tmp
for file in check audit verify; do
    "${CXX:-g++}" -O3 -ffp-contract=off -std=c++17 -Wall -Wextra -pedantic \
        -fsanitize=undefined -fno-sanitize-recover=all "$file.cpp" -lgmpxx -lgmp -o "$tmp/$file"
    if test "$file" = check; then
        "$tmp/check" > "$tmp/output"
    else
        export file
        printf '%s\n' 0 1 2 3 8 9 4 5 10 11 6 7 | xargs -P4 -n1 sh -c \
            '"$tmp/$file" "$1" >"$tmp/$file.$1"' run
        cat "$tmp/$file".[0-9] "$tmp/$file".1[0-1] >> "$tmp/output"
    fi
done
cat "$tmp/output"
diff -u check.txt "$tmp/output"
