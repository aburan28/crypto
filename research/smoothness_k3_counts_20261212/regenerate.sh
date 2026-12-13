#!/usr/bin/env bash
# Optional discovery with the pinned HiGHS C API. Pass the replay export directory.
set -euo pipefail
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base=$(cd "${1:?replay export}" && pwd)
src=../smoothness_k3_partition_20261212/generate.rs
patch --fuzz=0 -o "$tmp/saturated.rs" "$src" < saturated.patch
build=(rustc --edition=2021 -O -L "${LD_LIBRARY_PATH%%:*}")
"${build[@]}" "$src" -o "$tmp/search"
"${build[@]}" "$tmp/saturated.rs" -o "$tmp/saturated"
"${build[@]}" lift.rs -o "$tmp/lift"
cd "$tmp"
ln -s "$base/top" "$base/active-mixed" "$base/base/base/base/base/base/projection.tsv" .
mkdir part
./saturated 2 0 1 22 > saturated.log
mv part restricted
./lift restricted lifted
mkdir part
./search 2 17 105 22 > active.log
./search 4 0 1 22 > higher.log
grep '^DONE' ./*.log
for f in lifted/* part/22-2-017-* part/22-4-*; do cat "$f"; echo; done | cmp - "$base/boundary"
echo 'All boundary certificates matched.'
