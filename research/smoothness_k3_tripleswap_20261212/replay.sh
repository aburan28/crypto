#!/usr/bin/env bash
# Use an empty EXPORT_DIR to preserve outputs.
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
prior=../smoothness_k3_closure_20261212
if [[ -n ${PRIOR_DIR:-} ]]; then
    ln -s "$(cd "$PRIOR_DIR" && pwd)" "$out/base"
else
    (cd "$prior" && EXPORT_DIR="$out/base" bash replay.sh)
fi
(cd "$out/base" && sha256sum --quiet -c "$here/$prior/EXPORTS.sha256")
frontier="$out/base/base"
p="$frontier/base/base"
s="$p/base/base"
(cd "$frontier" && sha256sum --quiet -c "$here/../smoothness_k3_frontier_20261212/EXPORTS.sha256")
(cd "$p" && sha256sum --quiet -c "$here/../smoothness_k3_partition_20261212/records/signed.sha256")
(cd "$s" && sha256sum --quiet -c "$here/../smoothness_k3_overlap_20261212/records/signed.sha256")
ln -s "$out/base/top" "$out/"
(cd "$out/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")
(cd "$out/top/free/triples/two" && sha256sum --quiet -c "$here/../smoothness_k3_two_20261211/EXPORTS.sha256")
cp "$frontier/active-mixed" "$out/"
mkdir "$out/seeds"
for i in {0..3}; do cp "$p/repaired-$i/witness" "$out/seeds/$i"; done
for i in {0..5}; do cp "$s/repaired-$i/witness" "$out/seeds/$((i+4))"; done
cp ../smoothness_k3_four_20261212/records/witness "$out/seeds/10"
bash signed.sh "$out" | tee "$tmp/signed.txt"
cmp "$tmp/signed.txt" records/signed.txt
cmp "$out/signed.sha256" records/signed.sha256
cmp "$out/seeds.tsv" records/seeds.tsv
build=(rustc --edition=2021 -C overflow-checks=yes -O)
"${build[@]}" --test search.rs -o "$tmp/tests"
"$tmp/tests"
"${build[@]}" search.rs -o "$tmp/search"
(cd "$out" && "$tmp/search")
cmp "$out/counts.tsv" records/counts.tsv
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
echo 'All removal sets, signed words and controls matched.'
