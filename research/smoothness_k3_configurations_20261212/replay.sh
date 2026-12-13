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
for f in configurations audit; do
    rustc --edition=2021 -C overflow-checks=yes -O "$f.rs" -o "$tmp/$f"
done
(cd "$out" && "$tmp/configurations") | tee "$tmp/result"
cmp "$tmp/result" records/verify.txt
cmp "$out/membership.tsv" records/membership.tsv
for z in {18..21}; do xz -dc "records/z$z.tsv.xz" | cmp - "$out/z$z.tsv"; done
(cd "$out" && "$tmp/audit") | tee "$tmp/check"
cmp "$tmp/check" records/audit.txt
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")

mkdir "$tmp/bad"
cd "$tmp/bad"
ln -s "$out"/{top,membership.tsv,z19.tsv,z20.tsv,z21.tsv} .
sed '2d' "$out/z18.tsv" > z18.tsv
if "$tmp/audit" > missing 2>&1; then exit 1; fi
grep 'incomplete or extra assignment' missing
awk -F '\t' 'BEGIN { OFS="\t" } NR==2 { $7++ } { print }' "$out/z18.tsv" > z18.tsv
if "$tmp/audit" > damage 2>&1; then exit 1; fi
grep 'assertion.*failed' damage
echo 'Configuration and negative checks passed.'
