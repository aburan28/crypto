#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c FROZEN.sha256
sha256sum -c SLICE.sha256
sha256sum -c NATIVE.sha256
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
if [ "$#" -ge 1 ]
then
    prior=$(cd "$1" && pwd)
    if [ "$#" -ge 2 ]; then
        earlier=$(cd "$2" && pwd)
        (cd "$prior" && sh replay.sh "$earlier")
    else
        (cd "$prior" && sh replay.sh)
    fi
    awk '/^p=/{gsub("p=","",$1);gsub("signed=","",$2);print $1,$2}' "$prior/census.txt" > "$scratch/signed.txt"
    cmp signed.txt "$scratch/signed.txt"
    cmp intervals.rs "$prior/intervals.rs"
    sed -n '/^fn hankel/,/^fn run/{ /^fn run/!p; }' "$prior/census.rs" | cmp determinants.rs -
else
    cp signed.txt "$scratch/"
fi
for name in boxes products pencils slice
do
    rustc --edition=2021 -O -D warnings -C overflow-checks=yes "$name.rs" -o "$scratch/$name"
    (cd "$scratch" && "./$name" > "$name.txt")
    diff -u "$name.txt" "$scratch/$name.txt"
done
echo 'All genus-three box, frequency, rotation and family checks matched.'
