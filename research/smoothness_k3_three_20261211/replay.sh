#!/usr/bin/env bash
# Run in this directory. Add --examples to skip the original census.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
for name in read check; do
    rustc --edition=2021 -O -C overflow-checks=yes --test "$name.rs" -o "$work/test"
    "$work/test"
    rustc --edition=2021 -O -C overflow-checks=yes "$name.rs" -o "$work/$name"
done
"$work/check" --examples > "$work/examples.txt"
cmp examples.txt "$work/examples.txt"
query() {
    expected=$1
    shift
    "$work/read" "$@" > "$work/answer"
    test "$(sed -n 1p "$work/answer")" = "$expected"
}
query 'height=38 least_cap=8 word=[269, 2316, 1253]' examples 4 163 556 5551
query 'height=44 least_cap=8 word=[20, -2322, -2121]' examples 4 710 4616 0
query 'height=14 least_cap=6 word=[58, 1039, -1000]' examples 7 1 305 1383
echo "Matched the sampled lower bounds and signed constructions."
if [[ "$*" == --examples ]]; then exit 0; fi
test "$#" = 0
out=${EXPORT_DIR:-$work/result}
mkdir -p "$out/uncapped"
out=$(cd "$out" && pwd)
(cd ../smoothness_k3_uncapped_20261211 && EXPORT_DIR="$out/uncapped" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --target-dir "$work/build" --release
"$work/build/release/surface-sections" --k3-panel three ../smoothness_k3_panel_20261211/traces "$out/uncapped" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
for id in 4 5 7 8; do cmp records/counts-$id.tsv "$out/counts-$id.tsv"; done
"$work/check" "$out" > "$work/checks.txt"
cmp checks.txt "$work/checks.txt"
bash examples.sh "$out" "$work/examples"
diff -ru examples "$work/examples"
query 'height=38 least_cap=8 word=[4, -2316, -1253]' "$out" 4 163 556 2640
query 'height=12 least_cap=0 word=[200, 185]' "$out" 4 8191 0 3262
query 'height=12 least_cap=0 word=[73, 88]' "$out" 4 8191 0 4929
query 'height=0 least_cap=0 word=[]' "$out" 4 8191 O O
query 'height=20 least_cap=0 word=[22, 28, 88]' "$out" 4 1 426 1525
query 'height=20 least_cap=0 word=[251, 245, 185]' "$out" 4 1 426 6666
query 'Outside the specialization image.' "$out" 4 39 13 108
query 'Singular fibre.' "$out" 4 748 0 0
echo "Matched every three-letter export, failure count, sample and reader control."
