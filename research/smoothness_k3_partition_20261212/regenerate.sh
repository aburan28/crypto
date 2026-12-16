#!/usr/bin/env bash
# Run after replay. Argument is the export directory.
set -euo pipefail
export LC_ALL=C
base=$(cd "${1:?pass the export directory}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustc --edition=2021 -O -L "${LD_LIBRARY_PATH%%:*}" generate.rs -o "$tmp/gen"
cd "$tmp"
ln -s "$base/top" "$base/active-mixed" "$base/retained" "$base/base/base/base/base/projection.tsv" .
mkdir part
pids=()
for t in 0 12 23; do
    for mode in 2 4; do
        ./gen "$mode" 0 1 "$t" > "$t-$mode.log" &
        pids+=("$!")
    done
done
for pid in "${pids[@]}"; do wait "$pid"; done
grep '^DONE' ./*.log
for t in 0 12 23; do
    for f in part/"$t"-*; do cat "$f"; echo; done | cmp - "$base/$t-packing"
done
echo "All count and retained-set certificates matched."
