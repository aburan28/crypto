#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c FROZEN.sha256
sha256sum -c NATIVE.sha256
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cp control.csv "$scratch/"
for name in marked pointless branches certificate combine verify show
do
    rustc --edition=2021 -O -D warnings -C overflow-checks=yes "$name.rs" -o "$scratch/$name"
done
(
    cd "$scratch"
    set -- 5 7 11 13 17
    ./marked "$@" > marked.txt &
    pid=$!
    ./pointless "$@" > pointless.txt
    ./branches "$@" > branches.txt
    ./certificate > certificate.txt
    wait "$pid"
    ./combine > summary.txt
    ./verify > verified.txt
    for key in '11 70 +' '11 70 -' '17 1636 +' '17 1636 -'
    do
        ./show $key
    done > examples.txt
)
for file in p*_??.csv certificate.csv marked.txt pointless.txt branches.txt certificate.txt summary.txt verified.txt examples.txt
do
    diff -u "$file" "$scratch/$file"
done
echo "Every signed row, search counter, certificate, recount and example matched."
