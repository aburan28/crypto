#!/usr/bin/env bash
# Optional discovery. Point LD_LIBRARY_PATH at the pinned HiGHS library.
set -euo pipefail
export LC_ALL=C
base=$(cd "${1:?pass the replay export directory}" && pwd)
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustc -O --edition=2021 -C overflow-checks=yes -L "${LD_LIBRARY_PATH%%:*}" generate27.rs -o "$tmp/gen"
cd "$tmp"
ln -s "$base/top" "$base/base/projection.tsv" "$base/active-mixed" .
mkdir cert27 repair27
pids=()
for mode in 2 4; do
    for parity in 0 1; do
        ./gen "$mode" "$parity" > "$mode-$parity.log" &
        pids+=("$!")
    done
done
for pid in "${pids[@]}"; do wait "$pid"; done
grep -Fx 'OPEN {}' 2-0.log 2-1.log
grep -Fx 'OPEN {8, 14, 100, 118, 130}' 4-0.log
grep -Fx 'OPEN {19}' 4-1.log
for i in 8 14 19 100 118 130; do
    ./gen 4 "$i" tree > "tree-$i.log"
done
mkdir packed
for tag in 2-0 2-1 4-0 4-1; do
    files=(cert27/"$tag"-*)
    for ((i=0; i<${#files[@]}; i+=8)); do
        name=$(printf '%s-%03d' "$tag" "$i")
        for f in "${files[@]:i:8}"; do cat "$f"; echo; done |
            xz -6 -T1 > "packed/$name.xz"
    done
done
for index in $(sed -n 's/^OPEN {\([^}]*\)}$/\1/p' 4-?.log | tr -d ',' | tr ' ' '\n' | sort -nu); do
    files=(repair27/4-x"$index"-*)
    for ((i=0; i<${#files[@]}; i+=8)); do
        name=$(printf 'tree-%03d-%03d' "$index" "$i")
        for f in "${files[@]:i:8}"; do cat "$f"; echo; done |
            xz -6 -T1 > "packed/$name.xz"
    done
done

xz -dc packed/*.xz | cmp - "$base/packing"
echo 'All packing certificates regenerated.'
