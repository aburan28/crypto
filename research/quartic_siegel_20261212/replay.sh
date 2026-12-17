#!/bin/sh
set -eu
if [ "$#" -ne 0 ] && [ "$#" -ne 15 ]; then
    echo 'Usage: sh replay.sh [middle-dir inertia-dir faces-dir lefschetz-dir torelli-dir rotations-dir flags-dir selberg-dir residue-dir angles-dir tilt-dir lines-dir sieve-dir density-dir polarized-dir]' >&2
    exit 2
fi
if [ "$#" -eq 15 ]; then
    middle=$(cd "$1" && pwd)
    shift
    sh "$middle/replay.sh" "$@"
fi
cd "$(dirname "$0")"
sha256sum -c FROZEN.sha256
sha256sum -c NATIVE.sha256
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for program in labels flags budget; do
    rustc --edition=2021 -O -D warnings -C overflow-checks=yes "$program.rs" -o "$tmp/$program"
    "$tmp/$program" > "$tmp/$program.txt"
    diff -u "$program.txt" "$tmp/$program.txt"
done
echo 'Label, flag and budget checks matched.'
