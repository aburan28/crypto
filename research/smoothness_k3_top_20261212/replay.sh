#!/usr/bin/env bash
# Run from this directory with an empty EXPORT_DIR if retaining the results.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum --quiet -c SHA256SUMS
for name in solve check; do
    rustc --edition=2021 -C overflow-checks=yes -O --test "$name.rs" -o "$tmp/tests"
    "$tmp/tests"
    rustc --edition=2021 -C overflow-checks=yes -O "$name.rs" -o "$tmp/$name"
done
"$tmp/check" --compact > "$tmp/compact"
cmp compact.txt "$tmp/compact"
echo "Checked all compact support, deletion and dictionary certificates."
if [[ "$*" == --compact ]]; then exit 0; fi
test "$#" = 0
out=${EXPORT_DIR:-$tmp/out}
mkdir -p "$out"
out=$(cd "$out" && pwd)
crate=../smoothness_fp_20261205/native/surface-sections
prior=../smoothness_k3_pairfree_20261212
traces=../smoothness_k3_panel_20261211/traces
bin="$tmp/build/release/surface-sections"
if [[ -n "${PRIOR_DIR:-}" ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/free"
    cargo test --manifest-path "$crate/Cargo.toml" --target-dir "$tmp/build" --release
else
    (cd "$prior" && EXPORT_DIR="$out/free" bash replay.sh)
fi
(cd "$out/free" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
(cd "$out/free/triples/two" && sha256sum --quiet -c "$here/../smoothness_k3_two_20261211/EXPORTS.sha256")
cargo build --manifest-path "$crate/Cargo.toml" --target-dir "$tmp/build" --release
if [[ -n "${PRIOR_DIR:-}" ]]; then
    # Regression for the shared row selector on the unchanged input population.
    mkdir "$tmp/older"
    older=../smoothness_k3_triples_20261211
    "$bin" --k3-panel triples "$traces" "$out/free/triples/two" "$tmp/older" > "$tmp/log"
    cmp "$older/run.txt" "$tmp/log"
    rustc --edition=2021 -O -C overflow-checks=yes "$older/grid.rs" -o "$tmp/grid"
    "$tmp/grid" "$tmp/older"
    (cd "$tmp/older" && sha256sum --quiet -c "$here/$older/EXPORTS.sha256")
    echo "Matched the earlier triples regression on the regenerated pair export."
fi
"$bin" --k3-panel top "$traces" "$out/free" "$out" > "$tmp/run"
cmp run.txt "$tmp/run"
"$tmp/solve" "$out" > "$tmp/solve-log"
cmp solve.txt "$tmp/solve-log"
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
for f in records/*.tsv; do
    if [[ "$f" != records/lifts-* ]]; then cmp "$f" "$out/${f##*/}"; fi
done
"$tmp/check" "$out" > "$tmp/checks"
cmp checks.txt "$tmp/checks"
rustc --edition=2021 -O -C overflow-checks=yes read.rs -o "$out/read"
query() {
    local expected=$1
    shift
    "$out/read" "$out" "$@" > "$tmp/answer"
    test "$(head -1 "$tmp/answer")" = "$expected"
}
query 'height=36 old=4 word=[-27781, -25245]' 4 163 7756 3879
query 'height=36 old=4 word=[27781, 25245]' 4 163 7756 4312
query 'height=36 old=4 word=[-27781, -25245]' 4 1415 7385 1870
query 'height=28 old=4 word=[-30697, 12692]' 8 627 5737 0
query 'height=14 old=3 P=0 T=12 word=[220, -11575]' 4 8191 1 1697
query 'height=8 least_cap=0 word=[-1000]' 7 0 524 3608
query 'height=0 least_cap=0 word=[]' 4 8191 O O
query 'Outside the specialization image.' 4 39 13 108
query 'Singular fibre.' 4 748 0 0
echo "Matched all expanded records, independent checks and signed queries."
