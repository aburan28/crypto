#!/usr/bin/env bash
# Run in this directory. Use a fresh EXPORT_DIR to keep the generated files.
set -euo pipefail
export LC_ALL=C
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
out=${EXPORT_DIR:-$tmp/results}
mkdir -p "$out"
out=$(cd "$out" && pwd)
test -z "$(ls -A "$out")"
sha256sum --quiet -c SHA256SUMS
prior=../smoothness_k3_top_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/top"
else
    (cd "$prior" && EXPORT_DIR="$out/top" bash replay.sh)
fi
(cd "$out/top" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
(cd "$out/top/free" && sha256sum --quiet -c "$here/../smoothness_k3_pairfree_20261212/EXPORTS.sha256")
(cd "$out/top/free/triples/two" && sha256sum --quiet -c "$here/../smoothness_k3_two_20261211/EXPORTS.sha256")
build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" --test verify.rs -o "$tmp/tests"
"$tmp/tests"
for name in project verify search upper read; do
    "${build[@]}" "$name.rs" -o "$out/$name"
done
for name in project verify search upper; do
    "$out/$name" "$out" | tee "$tmp/$name.log"
    cmp "$tmp/$name.log" "records/$name.txt"
done
cat records/selected-*.tsv | cmp - "$out/selected.tsv"
for f in branches.tsv impact.tsv; do cmp "records/$f" "$out/$f"; done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
query() {
    local expected=$1
    shift
    "$out/read" "$out" "$@" > "$tmp/answer"
    test "$(head -1 "$tmp/answer")" = "$expected"
}
query 'height=36 old=4 word=[-31621, 16705]' 163 7756 3879
query 'height=36 old=4 word=[31621, -16705]' 163 7756 4312
query 'height=36 old=4 word=[-31621, 16705]' 1415 7385 1870
query 'height=36 old=4 word=[31621, -16705]' 1415 7385 6321
query 'height=14 old=3 P=0 T=12 word=[220, -11575]' 8191 1 1697
query 'height=0 least_cap=0 word=[]' 8191 O O
query 'Outside the specialization image.' 39 13 108
query 'Singular fibre.' 748 0 0
echo 'All integer bounds, discovery, signed records and reader controls matched.'
