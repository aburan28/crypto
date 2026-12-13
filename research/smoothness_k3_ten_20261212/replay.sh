#!/usr/bin/env bash
# Prior input is the certified folded export. Run from this directory.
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
prior=../smoothness_k3_folded_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
ln -s "$out/base/top" "$out/"
(cd "$out/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
bash build.sh "$tmp"
rustc --edition=2021 -O -C overflow-checks=yes compare.rs -o "$tmp/compare"
cp "$out/base/active-mixed" "$out/"
ln -s "$out/base/22-packing" "$out/"
xz -dc records/four/*.xz > "$out/first"
(cd "$out" && "$tmp/fold" expand first four)
# Preserve the larger mixed records in their original order.
cp "$out/four" "$out/10-packing"
awk -v RS='' -v ORS='\n\n' '$1==4' "$out/base/11-packing" >> "$out/10-packing"
"$tmp/verify" "$out" conditional | tee "$tmp/results"
(cd "$out" && "$tmp/compare") | tee -a "$tmp/results"
cmp "$tmp/results" records/verify.txt
for f in cases packing; do
    cmp "$out/10-$f.tsv" "records/10-$f.tsv"
    cmp "$out/22-$f.tsv" "$out/base/22-$f.tsv"
done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
mkdir "$tmp/bad"
ln -s "$out/top" "$out/22-packing" "$tmp/bad/"
awk -v RS='' -v ORS='\n\n' '{
    split($0, lines, "\n")
    if (!removed && $1==2 && split(lines[1], fields, " ") > 4) { removed=1; next }
    print
}
END { if (!removed) exit 1 }' "$out/10-packing" > "$tmp/bad/10-packing"
if "$tmp/verify" "$tmp/bad" conditional > "$tmp/negative" 2>&1; then
    echo 'Missing leaf accepted' >&2
    exit 1
fi
grep -E 'incomplete case|uncovered case' "$tmp/negative"
# A larger mixed proof cannot be silently reinterpreted at ten.
awk '/^4 -?[0-9]+ 11 / { $3=10; print; exit }' "$out/10-packing" > "$tmp/bad/10-packing"
test -s "$tmp/bad/10-packing"
if "$tmp/verify" "$tmp/bad" conditional > "$tmp/threshold" 2>&1; then
    echo 'Changed threshold accepted' >&2
    exit 1
fi
grep -q 'left: 10' "$tmp/threshold"
grep -q 'right: 11' "$tmp/threshold"
echo 'Both partitions and both negative controls passed.'
