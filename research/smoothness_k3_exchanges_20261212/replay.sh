#!/usr/bin/env bash
# Use an empty EXPORT_DIR to keep the outputs.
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
prior=../smoothness_k3_partition_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256" && sha256sum --quiet -c "$here/$prior/records/signed.sha256")
(cd "$out/base/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
ln -s "$out/base/top" "$out/base"/repaired-{0..3} "$out/"
build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" --test exchange.rs -o "$tmp/tests"
"$tmp/tests"
"${build[@]}" exchange.rs -o "$tmp/exchange"
(cd "$out" && "$tmp/exchange") | tee "$out/verify.txt"
cmp "$out/verify.txt" records/verify.txt
cmp "$out/pairs.tsv" records/pairs.tsv
echo "All component, option and exchange checks matched."
