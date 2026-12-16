#!/usr/bin/env bash
# Optional. The numerical discovery runs independently of replay.
set -euo pipefail
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base=$(cd "${1:?pass the frontier export}" && pwd)
src=../smoothness_k3_partition_20261212/generate.rs
patch --fuzz=0 -o "$tmp/bylane.rs" "$src" < lanes.patch
build=(rustc --edition=2021 -O -L "${LD_LIBRARY_PATH%%:*}")
"${build[@]}" "$src" -o "$tmp/search"
"${build[@]}" "$tmp/bylane.rs" -o "$tmp/bylane"
"${build[@]}" -C overflow-checks=yes select.rs -o "$tmp/select"
cd "$tmp"
ln -s "$base/top" "$base/active-mixed" "$base/base/base/base/base/base/base/projection.tsv" .
mkdir part
./search 2 0 1 11 > eleven.log
for f in part/*; do cat "$f"; echo; done | cmp - "$base/eleven"
mv part eleven
cat "$base/base/boundary" > raw
for lane in first second quarter; do
    mkdir part
    ./bylane 2 0 1 22 "$lane" > "$lane.log"
    mv part "$lane"
    for f in "$lane"/*; do cat "$f"; echo; done >> raw
done
grep '^DONE' ./*.log
./select 22 raw 22-packing
cmp 22-packing "$base/22-packing"
echo 'All selected certificates match.'
