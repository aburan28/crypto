#!/usr/bin/env bash
# Run from the study directory. To keep all output, set EXPORT_DIR to a fresh directory.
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
prior=../smoothness_k3_partition_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
ln -s "$out/base/top" "$out/top"
(cd "$out/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
build=(rustc --edition=2021 -O -C overflow-checks=yes)
for file in verify lift; do
    "${build[@]}" --test "$file.rs" -o "$tmp/tests"
    "$tmp/tests"
done
"${build[@]}" verify.rs -o "$tmp/check"
bash regression.sh "$tmp/check" "$out/base"
xz -dc records/boundary/*.xz > "$out/boundary"
"$tmp/check" "$out" boundary | tee "$tmp/bounds"
cmp "$tmp/bounds" records/boundary.txt
for file in mixed-pairs forest thirds boundary-cases boundary-cost; do
    cmp "$out/$file.tsv" "records/$file.tsv"
done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
echo 'All mixed products, branches and prior regressions passed.'
