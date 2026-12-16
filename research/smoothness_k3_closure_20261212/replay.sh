#!/usr/bin/env bash
# Run here. To keep the sorted binary stream, supply an empty EXPORT_DIR.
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
partition=../smoothness_k3_partition_20261212
p="$out/base/base/base"
(cd "$p" && sha256sum --quiet -c "$here/$partition/EXPORTS.sha256" && sha256sum --quiet -c "$here/$partition/records/signed.sha256")
(cd "$out/base/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
ln -s "$out/base/top" "$p"/repaired-{0..3} "$out/"
bash build.sh "$tmp/build"
build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" --test orbits.rs -o "$tmp/tests"
"$tmp/tests"
"${build[@]}" orbits.rs -o "$tmp/orbits"
(cd "$out" && "$tmp/build/closure" && "$tmp/orbits") | tee "$out/verify.txt"
for file in verify.txt layers.tsv frequency.tsv orbits.tsv; do
    cmp "$out/$file" "records/$file"
done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
echo 'All closure counts, reflection and sorted vertices matched.'
