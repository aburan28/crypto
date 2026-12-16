#!/usr/bin/env bash
# Run in this directory. A preserved input is a #7963 frontier export.
set -euo pipefail
export LC_ALL=C
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
out=${EXPORT_DIR:-$tmp/out}
mkdir -p "$out"
out=$(cd "$out" && pwd)
test -z "$(ls -A "$out")"
sha256sum --quiet -c SHA256SUMS
prior=../smoothness_k3_frontier_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
(cd "$out/base/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
ln -s "$out/base/top" "$out/base/22-packing" "$out/"
build=(rustc --edition=2021 -C overflow-checks=yes -O)
reader=../smoothness_k3_counts_20261212/verify.rs
for f in "$reader" fold.rs "$prior/select.rs"; do
    "${build[@]}" --test "$f" -o "$tmp/tests"
    "$tmp/tests"
done
"${build[@]}" "$reader" -o "$tmp/check"
"${build[@]}" fold.rs -o "$tmp/fold"
"${build[@]}" "$prior/reflection.rs" -o "$tmp/reflect"
cp "$out/base/active-mixed" "$out/"
(cd "$out" && "$tmp/reflect")
cmp "$out/reflection.tsv" "$out/base/reflection.tsv"
xz -dc records/five/*.xz > "$out/first"
(cd "$out" && "$tmp/fold" expand first "$tmp/both")
cat "$out/base/eleven" "$tmp/both" > "$out/11-packing"
"$tmp/check" "$out" adjacent | tee "$tmp/result"
cmp "$tmp/result" records/verify.txt
for f in cases packing; do
    cmp "$out/11-$f.tsv" "records/11-$f.tsv"
    cmp "$out/22-$f.tsv" "$out/base/22-$f.tsv"
done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
# The full integer checker must fail if one required split leaf goes missing.
mkdir "$tmp/bad"
ln -s "$out/top" "$out/22-packing" "$tmp/bad/"
awk -v RS='' -v ORS='\n\n' '{
    split($0, lines, "\n")
    if (!removed && split(lines[1], fields, " ") > 4) { removed=1; next }
    print
}
END { if (!removed) exit 1 }' "$out/11-packing" > "$tmp/bad/11-packing"
if "$tmp/check" "$tmp/bad" adjacent > "$tmp/negative" 2>&1; then
    echo 'Missing leaf accepted' >&2
    exit 1
fi
grep -E 'incomplete case|uncovered case' "$tmp/negative"
echo 'Both integer partitions and negative control passed.'
