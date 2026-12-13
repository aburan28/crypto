#!/usr/bin/env bash
# From this folder, set EXPORT_DIR to an empty directory to retain results.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
for program in check read; do
    rustc --edition=2021 -O -C overflow-checks=yes --test "$program.rs" -o "$work/tests"
    "$work/tests"
    rustc --edition=2021 -O -C overflow-checks=yes "$program.rs" -o "$work/$program"
done
"$work/check" --examples > "$work/examples.txt"
cmp examples.txt "$work/examples.txt"
echo "Matched the sampled charges, obstructions and constructions."
if [[ "$*" == --examples ]]; then exit 0; fi
test "$#" = 0
out=${EXPORT_DIR:-$work/result}
mkdir -p "$out/uncapped" "$work/three"
out=$(cd "$out" && pwd)
(cd ../smoothness_k3_uncapped_20261211 && EXPORT_DIR="$out/uncapped" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --target-dir "$work/build" --release
exe=$work/build/release/surface-sections
rows=../smoothness_k3_panel_20261211/traces
prev=$here/../smoothness_k3_three_20261211
"$exe" --k3-panel three "$rows" "$out/uncapped" "$work/three" > "$work/previous.txt"
cmp "$prev/run.txt" "$work/previous.txt"
(cd "$work/three" && sha256sum --quiet -c "$prev/EXPORTS.sha256")
echo "Matched the three-letter regression."
"$exe" --k3-panel two "$rows" "$out/uncapped" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
for f in records/*.tsv; do cmp "$f" "$out/${f##*/}"; done
"$work/check" "$out" > "$work/checks.txt"
cmp checks.txt "$work/checks.txt"
query() {
    expected=$1
    shift
    "$work/read" "$out" "$@" > "$work/answer"
    test "$(sed -n 1p "$work/answer")" = "$expected"
}
query 'height=28 least_cap=12 word=[5030, 2656]' 4 163 2105 231
query 'height=38 impossible with two letters (old length 5)' 4 163 556 5551
query 'height=14 least_cap=6 word=[1119, 155]' 7 0 33 1149
query 'height=14 least_cap=6 word=[-1119, 118]' 7 0 33 2944
query 'height=14 least_cap=6 word=[1042, 142]' 7 11 2117 0
query 'height=8 least_cap=0 word=[-1000]' 7 0 524 3608
query 'height=14 least_cap=6 word=[1001, 237]' 4 8191 1 6494
query 'height=12 least_cap=0 word=[200, 185]' 4 8191 0 3262
query 'height=0 least_cap=0 word=[]' 4 8191 O O
query 'Outside the specialization image.' 4 39 13 108
query 'Singular fibre.' 4 748 0 0
echo "Matched every two-letter export, frontier, selected-lift comparison and query control."
