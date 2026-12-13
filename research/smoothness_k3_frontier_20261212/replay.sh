#!/usr/bin/env bash
# Run here. Set EXPORT_DIR to a fresh directory to retain all outputs.
set -euo pipefail
export LC_ALL=C
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
out=${EXPORT_DIR:-$tmp/result}
mkdir -p "$out"
out=$(cd "$out" && pwd)
test -z "$(ls -A "$out")"
sha256sum --quiet -c SHA256SUMS
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd ../smoothness_k3_counts_20261212 && EXPORT_DIR="$out/base" bash replay.sh)
fi
bash regression.sh "$out/base"
ln -s "$out/base/top" "$out/top"
bash build.sh "$tmp/build"

# Exact-four takes the new bound. Five or more retains its original bound.
xz -dc records/eleven/*.xz > "$out/eleven"
cp "$out/eleven" "$out/11-packing"
awk -v RS='' -v ORS='\n\n' '$1==4' "$out/base/base/12-packing" >> "$out/11-packing"
# Reuse the earlier proofs in the 22-zero implication.
cat "$out/base/boundary" > "$out/22-packing"
xz -dc records/twenty-two/*.xz >> "$out/22-packing"
"$tmp/build/check" "$out" adjacent | tee "$tmp/result.txt"
cmp "$tmp/result.txt" records/verify.txt
rustc --edition=2021 -C overflow-checks=yes -O reflection.rs -o "$tmp/reflection"
(cd "$out" && "$tmp/reflection")
cmp "$out/reflection.tsv" records/reflection.tsv
for n in 11 22; do
    cmp "$out/$n-cases.tsv" "records/$n-cases.tsv"
    cmp "$out/$n-packing.tsv" "records/$n-packing.tsv"
done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
# Removing a split leaf must also fail in the independent reader.
mkdir "$tmp/negative"
ln -s "$out/top" "$out/11-packing" "$tmp/negative/"
awk -v RS='' -v ORS='\n\n' '{
    split($0, lines, "\n")
    if (!removed && split(lines[1], fields, " ") > 4) { removed=1; next }
    print
}
END { if (!removed) exit 1 }' "$out/22-packing" > "$tmp/negative/22-packing"
if "$tmp/build/check" "$tmp/negative" adjacent > "$tmp/out" 2> "$tmp/err"; then
    echo 'Incorrectly accepted missing proof' >&2
    exit 1
fi
grep -E 'incomplete case|uncovered case' "$tmp/err"
echo 'All frontier and negative checks passed.'
