#!/usr/bin/env bash
# Optional construction in an isolated directory. Reuse the prior signed exports.
set -euo pipefail
export LC_ALL=C
base=$(cd "${1:?pass the replay export directory}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustc --edition=2021 -O -L "${LD_LIBRARY_PATH%%:*}" generate.rs -o "$tmp/gen"
cd "$tmp"
ln -s "$base/top" "$base/base/base/projection.tsv" "$base/active-mixed" .
mkdir out28 out33 packed
cp "$base/cores" .
pids=()
for mode in 2 4; do
    for parity in 0 1; do
        ./gen "$mode" "$parity" 2 > "$mode-$parity.log" &
        pids+=("$!")
    done
done
for pid in "${pids[@]}"; do wait "$pid"; done
grep '^DONE' ?-?.log
for tag in 2-000 2-001 4-000 4-001; do
    files=(out28/"$tag"-*)
    for ((i=0; i<${#files[@]}; i+=6)); do
        name=$(printf '%s-%04d' "$tag" "$i")
        for f in "${files[@]:i:6}"; do cat "$f"; echo; done |
            xz -6 -T1 > "packed/$name.xz"
    done
done
xz -dc packed/*.xz | cmp - "$base/packing"
for id in {0..5}; do
    for mode in 2 4; do
        ./gen "$mode" "$id" 2 repair > "repair-$mode-$id.log"
    done
done
for f in out33/*; do cat "$f"; echo; done | cmp - "$base/repair-packing"
echo 'Rebuilt all rounded packing certificates.'
