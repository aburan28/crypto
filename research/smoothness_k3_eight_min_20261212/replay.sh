#!/usr/bin/env bash
# Run in this study directory. Use fresh directories for generated files.
set -euo pipefail
export LC_ALL=C
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum --quiet -c SHA256SUMS
test "$#" = 0
out=${EXPORT_DIR:-$tmp/out}
mkdir -p "$out"
out=$(cd "$out" && pwd)
test -z "$(ls -A "$out")"
prior=../smoothness_k3_top_20261212
if [[ -z "${PRIOR_DIR:-}" ]]; then
    (cd "$prior" && EXPORT_DIR="$out/top" bash replay.sh)
else
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/top"
fi
(cd "$out/top" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
(cd "$out/top/free" && sha256sum --quiet -c "$here/../smoothness_k3_pairfree_20261212/EXPORTS.sha256")
(cd "$out/top/free/triples/two" && sha256sum --quiet -c "$here/../smoothness_k3_two_20261211/EXPORTS.sha256")
compile=(rustc --edition=2021 -O -C overflow-checks=yes)
"${compile[@]}" --test verify.rs -o "$tmp/tests"
"$tmp/tests"
for name in project upper verify read; do
    "${compile[@]}" "$name.rs" -o "$out/$name"
done
"$out/project" "$out" --discovery
"$out/project" "$out" | tee "$tmp/model"
cmp records/projection.txt "$tmp/model"
"$out/upper" "$out" | tee "$tmp/upper"
cmp records/upper.txt "$tmp/upper"
cmp records/selected.tsv "$out/selected.tsv"
cmp records/impact.tsv "$out/impact.tsv"
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
query() {
    local expected=$1
    shift
    "$out/read" "$out" "$@" > "$tmp/answer"
    test "$(head -1 "$tmp/answer")" = "$expected"
}
query 'height=28 old=4 word=[-30697, 12692]' 627 5737 0
query 'height=28 old=4 word=[-26468, 12813]' 1105 6732 0
query 'height=28 old=4 word=[-30697, -12860]' 5285 2490 0
query 'height=28 old=4 word=[-26468, -12768]' 6726 246 0
query 'height=30 old=4 word=[-19411, 11385]' 655 67 3136
query 'height=30 old=4 word=[19411, -11385]' 655 67 5055
query 'height=0 least_cap=0 word=[]' 8191 O O
query 'Outside the specialization image.' 6 4 264
query 'Singular fibre.' 908 0 0
echo 'Signed queries matched.'
if [[ -n "${PROOF_DIR:-}" ]]; then
    proof=$(cd "$PROOF_DIR" && pwd)
    for f in "$proof"/part-*; do ln -s "$f" "$out/"; done
else
    lib=${HIGHS_LIB:?Provide a native HiGHS library directory or set PROOF_DIR}
    "${compile[@]}" generate.rs -L "$lib" -o "$tmp/generate"
    LD_LIBRARY_PATH="$lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" "$tmp/generate" "$out" 12 > "$out/generation.log"
    awk '{n+=$NF}END{print "LP calls",n}' "$out/generation.log"
fi
"$out/verify" "$out" > "$out/verified.txt"
tail -1 "$out/verified.txt"
(cd "$out" && sha256sum --quiet -c "$here/PROOF.sha256")
cmp records/verified.txt "$out/verified.txt"
echo 'All integer certificates matched the reference proof.'
