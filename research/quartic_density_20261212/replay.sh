#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c FROZEN.sha256
sha256sum -c PAIRS.sha256
sha256sum -c NATIVE.sha256
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
for name in census frequencies rotations controls
do
    rustc --edition=2021 -D warnings -C overflow-checks=yes -O "$name.rs" -o "$scratch/$name"
done
if [ "$#" -gt 0 ]
then
    prior=$(cd "$1" && pwd)
    (cd "$prior" && sh replay.sh)
    (cd "$scratch" && ./controls "$prior" > controls.txt)
    for f in control*.csv controls.txt
    do
        cmp "$f" "$scratch/$f"
    done
else
    cp control*.csv "$scratch/"
fi
(
    cd "$scratch"
    ./census > census.txt
    ./frequencies > frequencies.txt
    ./rotations > rotations.txt
)
for f in census.txt frequencies.txt rotations.txt
do
    diff -u "$f" "$scratch/$f"
done
echo 'All frozen checks matched.'
