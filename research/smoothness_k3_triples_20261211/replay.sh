#!/usr/bin/env bash
# Set EXPORT_DIR to retain the combined export and its two readers.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
for name in check read; do
    rustc --edition=2021 -O -C overflow-checks=yes --test "$name.rs" -o "$work/tests"
    "$work/tests"
done
rustc --edition=2021 -O -C overflow-checks=yes check.rs -o "$work/check"
"$work/check" --compact > "$work/compact.txt"
cmp compact.txt "$work/compact.txt"
echo "Matched all five-letter frontiers and every grid cell from compact records."
if [[ "$*" == --compact ]]; then exit 0; fi
test "$#" = 0
out=${EXPORT_DIR:-$work/result}
mkdir -p "$out/two"
out=$(cd "$out" && pwd)
prev=../smoothness_k3_two_20261211
(cd "$prev" && EXPORT_DIR="$out/two" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --target-dir "$work/build" --release
"$work/build/release/surface-sections" --k3-panel triples ../smoothness_k3_panel_20261211/traces "$out/two" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
rustc --edition=2021 -O -C overflow-checks=yes grid.rs -o "$work/grid"
"$work/grid" "$out"
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
for f in records/*.tsv; do
    if [[ $f == records/five-* ]]; then
        awk -f compact.awk "$out/${f##*/}" | cmp "$f" -
    else
        cmp "$f" "$out/${f##*/}"
    fi
done
"$work/check" "$out" > "$work/checks.txt"
cmp checks.txt "$work/checks.txt"
rustc --edition=2021 -O -C overflow-checks=yes "$prev/read.rs" -o "$out/read-two"
rustc --edition=2021 -O -C overflow-checks=yes read.rs -o "$out/read"
query() {
    expected=$1
    shift
    "$out/read" "$out" "$@" > "$work/answer"
    test "$(sed -n 1p "$work/answer")" = "$expected"
}
query 'height=44 P=0 T=14 word=[10053, -13468]' 4 710 386 3969 12 14
query 'height=44 P=0 T=14 word=[-10053, 13468]' 4 710 386 4222 12 14
query 'No mixed witness at P=12 T=14.' 4 710 386 3969 12 14 mixed
query 'height=44 P=0 T=14 word=[-12460, -14683]' 4 710 4616 0
query 'height=22 P=8 T=10 word=[1220, 10014]' 7 1419 2826 1355
query 'height=38 P=12 T=12 word=[-7280, -10493]' 4 163 556 2640
query 'height=14 least_cap=6 word=[1001, 237]' 4 8191 1 6494
query 'height=8 least_cap=0 word=[-1000]' 7 0 524 3608
query 'height=0 least_cap=0 word=[]' 4 8191 O O
query 'Outside the specialization image.' 4 39 13 108
query 'Singular fibre.' 4 748 0 0
echo "Matched every triple export, independent check and query control."
