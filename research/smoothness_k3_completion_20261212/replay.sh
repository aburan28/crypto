#!/usr/bin/env bash
# Prior input is the signed three-exchange export. Run from this directory.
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
prior=../smoothness_k3_tripleswap_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
ln -s "$out/base/top" "$out/"
(cd "$out/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
(cd "$out/base" && sha256sum --quiet -c signed.sha256)
ln -s "$out/base/seeds" "$out/"
rustc --edition=2021 -D warnings -C overflow-checks=yes -O search.rs -o "$tmp/search"
(cd "$out" && "$tmp/search")
for name in masks totals components nine; do
    cmp "$out/$name.tsv" "records/$name.tsv"
done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
mkdir "$tmp/bad"
cd "$tmp/bad"
ln -s "$out/top" .
cp -rL "$out/seeds" .
sed -i '1d' seeds/0
if "$tmp/search" > bad 2>&1; then exit 1; fi
grep 'assertion.*failed' bad
sed '2d' "$out/nine.tsv" > nine.tsv
if cmp -s nine.tsv "$here/records/nine.tsv"; then exit 1; fi
echo 'All overlap cases and controls matched.'
