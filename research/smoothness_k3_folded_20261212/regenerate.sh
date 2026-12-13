#!/usr/bin/env bash
# Optional numerical discovery only. No optimizer is used by replay.sh.
set -euo pipefail
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
front=$(cd "${1:?pass a frontier export from 7963}" && pwd)
out=$(cd "${2:?pass a folded export from this study}" && pwd)
src=../smoothness_k3_partition_20261212/generate.rs
patch --fuzz=0 -o "$tmp/reflected.rs" "$src" < reflected.patch
rustc --edition=2021 -L "${LD_LIBRARY_PATH%%:*}" -O "$tmp/reflected.rs" -o "$tmp/search"
rustc --edition=2021 -C overflow-checks=yes -O fold.rs -o "$tmp/fold"
rustc --edition=2021 -C overflow-checks=yes -O ../smoothness_k3_frontier_20261212/select.rs -o "$tmp/select"
cd "$tmp"
ln -s "$front/top" "$front/active-mixed" "$front/base/base/base/base/base/base/projection.tsv" .
mkdir refl
for lane in 0 1 2; do
    ./search 4 "$lane" 3 11 > "lane-$lane.log"
    tail -1 "lane-$lane.log"
done
for f in refl/*; do cat "$f"; echo; done > raw
./fold halve raw first
./fold expand first both
cat "$front/eleven" both > candidates
./select 11 candidates selected
cmp selected "$out/11-packing"
echo 'Selection after expansion matches.'
