#!/usr/bin/env bash
# Run from this directory. Use a fresh EXPORT_DIR to retain both readers.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum --quiet -c SHA256SUMS
build() { rustc --edition=2021 -O -C overflow-checks=yes "$@"; }
for name in check read; do
    build --test "$name.rs" -o "$tmp/test"
    "$tmp/test"
    build "$name.rs" -o "$tmp/$name"
done
"$tmp/check" --compact > "$tmp/compact"
cmp compact.txt "$tmp/compact"
build grid.rs -o "$tmp/grid"
cp records/joint-*.tsv "$tmp/"
"$tmp/grid" "$tmp"
cmp records/grid.tsv "$tmp/grid.tsv"
cmp records/frontier.tsv "$tmp/frontier.tsv"
echo "Matched compact examples, pair and five-letter projections, grid and frontiers."
if [[ "$*" == --compact ]]; then exit 0; fi
test "$#" = 0
out=${EXPORT_DIR:-$tmp/expanded}
mkdir -p "$out/triples"
out=$(cd "$out" && pwd)
(cd ../smoothness_k3_triples_20261211 && EXPORT_DIR="$out/triples" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --release --target-dir "$tmp/build"
"$tmp/build/release/surface-sections" --k3-panel pairfree ../smoothness_k3_panel_20261211/traces "$out/triples/two" "$out" > "$tmp/run"
cmp run.txt "$tmp/run"
"$tmp/grid" "$out"
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
for f in records/*.tsv; do cmp "$f" "$out/${f##*/}"; done
"$tmp/check" "$out" > "$tmp/checks"
cmp checks.txt "$tmp/checks"
cp "$tmp/read" "$out/"
cp "$out/triples/read-two" "$out/"
query() {
    local expected=$1
    shift
    "$out/read" "$out" "$@" > "$tmp/answer"
    test "$(head -1 "$tmp/answer")" = "$expected"
}
query 'height=44 old=5 P=0 T=14 word=[10053, -13468]' 4 710 386 3969 0 16
grep -Fx 'Two triples required at T=16 = true' "$tmp/answer"
query 'height=24 old=3 P=0 T=16 word=[250, -24705]' 8 655 246 7934
query 'height=20 old=3 P=0 T=12 word=[10246, 11756]' 4 1 8025 0 0 16
grep -Fx 'Two triples required at T=16 = false' "$tmp/answer"
query 'height=14 old=3 P=0 T=12 word=[220, -11575]' 4 8191 1 1697
query 'height=22 old=4 P=8 T=10 word=[1220, 10015]' 7 2428 727 760 8 10
query 'No witness at P=0 T=12. Frontier [(0, 14, [64, 15086]), (8, 10, [1220, 10015]), (10, 0, [2666, 1642])]' 7 2428 727 760 0 12
query 'height=8 least_cap=0 word=[-1000]' 7 0 524 3608
query 'height=0 least_cap=0 word=[]' 4 8191 O O
query 'Outside the specialization image.' 4 39 13 108
query 'Singular fibre.' 4 748 0 0
echo "Matched all frontiers, expanded records, independent lower bounds and query controls."
