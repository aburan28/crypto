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
prior=../smoothness_k3_overlap_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
(cd "$out/base/base" && sha256sum --quiet -c "$here/../smoothness_k3_joint_20261212/EXPORTS.sha256")
(cd "$out/base/base/base" && sha256sum --quiet -c "$here/../smoothness_k3_four_20261212/EXPORTS.sha256")
ln -s "$out/base/top" "$out/top"
(cd "$out/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
(cd "$out/top/free" && sha256sum --quiet -c "$here/../smoothness_k3_pairfree_20261212/EXPORTS.sha256")
(cd "$out/top/free/triples/two" && sha256sum --quiet -c "$here/../smoothness_k3_two_20261211/EXPORTS.sha256")
build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" --test verify.rs -o "$tmp/tests"
"$tmp/tests"
"${build[@]}" verify.rs -o "$out/verify"

cp "$here/$prior/records/cores" "$out/"
cmp "$out/cores" "$out/base/cores"
xz -dc records/packed/*.xz > "$out/packing"
"$out/verify" "$out" | tee "$tmp/log"
cmp "$tmp/log" records/verify.txt
for f in shared packing.tsv; do cmp "$out/$f" "records/$f"; done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/records/signed.sha256")
echo 'All conditional lower bounds and prior witness digests matched.'
