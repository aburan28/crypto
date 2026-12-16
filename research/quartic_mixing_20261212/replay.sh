#!/bin/sh
set -eu
if [ "$#" -ne 0 ] && [ "$#" -ne 23 ]; then
    echo 'Usage: sh replay.sh [stress-dir flux-dir average-dir endpoint-dir extreme-dir eight-dir angular-dir siegel-dir middle-dir inertia-dir faces-dir lefschetz-dir torelli-dir rotations-dir flags-dir selberg-dir residue-dir angles-dir tilt-dir lines-dir sieve-dir density-dir polarized-dir]' >&2
    exit 2
fi
if [ "$#" -eq 23 ]; then
    stress=$(cd "$1" && pwd)
    shift
    sh "$stress/replay.sh" "$@"
fi
cd "$(dirname "$0")"
sha256sum -c FROZEN.sha256
sha256sum -c NATIVE.sha256
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for program in frames radial budget; do
    rustc --edition=2021 -O -D warnings -C overflow-checks=yes "$program.rs" -o "$tmp/$program"
    "$tmp/$program" > "$tmp/$program.txt"
    diff -u "$program.txt" "$tmp/$program.txt"
done
echo 'Frame, radial and budget checks matched.'
