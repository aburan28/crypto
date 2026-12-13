#!/usr/bin/env bash
# Optional HiGHS discovery. Only replay.sh establishes the integer bounds.
set -euo pipefail
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
front=$(cd "${1:?pass the frontier export}" && pwd)
out=$(cd "${2:?pass the conditional export}" && pwd)
here=$PWD
bash build.sh "$tmp"
patch --fuzz=0 -o "$tmp/parent.rs" ../smoothness_k3_partition_20261212/generate.rs < ../smoothness_k3_folded_20261212/reflected.patch
patch --fuzz=0 -o "$tmp/all.rs" "$tmp/parent.rs" < all.patch
patch --fuzz=0 -o "$tmp/lanes.rs" "$tmp/all.rs" < lanes.patch
cd "$tmp"
sed '/\.step_by(stride)/a\        .filter(|q| matches!(*q, 26 | 63 | 148))' all.rs > target.rs
for f in all lanes target; do
    # Exit immediately after writing the requested discovery prefix.
    sed '/serial += 1;/a\                if serial == std::env::args().nth(5).unwrap().parse::<usize>().unwrap() { return; }' "$f.rs" > run.rs
    rustc -O --edition=2021 -L "${LD_LIBRARY_PATH%%:*}" run.rs -o "$f"
done
ln -s "$front/top" "$front/active-mixed" "$front/base/base/base/base/base/base/projection.tsv" .
mkdir ten21 ten24
while read -r f lane stride count; do
    "./$f" 2 "$lane" "$stride" 10 "$count" > "$f-$lane.log"
    test "$(grep -c ^PROOF "$f-$lane.log")" = "$count"
done < "$here/records/prefixes"
for f in ten21/* ten24/*; do cat "$f"; echo; done > raw
./fold halve raw first
./fold expand first both
./select 10 both selected
cmp selected "$out/four"
echo 'Discovery reproduced the expanded selection.'
