#!/bin/sh
set -eu
if [ "$#" -ne 0 ] && [ "$#" -ne 4 ]; then
    echo "Usage: sh replay.sh [line-dir sieve-dir density-dir polarized-dir]" >&2
    exit 2
fi
if [ "$#" -eq 4 ]; then
    lines=$(cd "$1" && pwd)
    sieve=$(cd "$2" && pwd)
    density=$(cd "$3" && pwd)
    polarized=$(cd "$4" && pwd)
    (cd "$lines" && sh replay.sh "$sieve" "$density" "$polarized")
fi
cd "$(dirname "$0")"
sha256sum -c FROZEN.sha256
sha256sum -c SHARED.sha256
sha256sum -c NATIVE.sha256
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for program in cone roots ledger; do
    rustc --edition=2021 -O -D warnings -C overflow-checks=yes "$program.rs" -o "$tmp/$program"
    "$tmp/$program" > "$tmp/$program.txt"
    diff -u "$program.txt" "$tmp/$program.txt"
done
echo 'Two-center box, determinant and exponent checks matched.'
