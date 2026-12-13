#!/usr/bin/env bash
# Optional. Use the pinned HiGHS build and the directory saved by replay.sh.
set -euo pipefail
export LC_ALL=C
out=$(cd "${1:?pass the replay output directory}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustc --edition=2021 -O -L "${LD_LIBRARY_PATH%%:*}" generate.rs -o "$tmp/gen"
cd "$tmp"
ln -s "$out/top" "$out/active-mixed" "$out/cores" "$out/base/base/base/projection.tsv" .
mkdir joint
for mode in 2 4; do
    while read -r slot; do echo "$mode $slot"; done <"$out/shared"
done | xargs -n2 -P4 bash -c './gen "$1" "$2" > "$1-$2.log"' _
grep -h '^step=' ?-*.log | wc -l
for f in joint/*; do cat "$f"; echo; done | cmp - "$out/packing"
echo 'All omission records regenerated.'
