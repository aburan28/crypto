#!/usr/bin/env bash
# Invoke the original coordinate reader for each dictionary separately.
set -euo pipefail
export LC_ALL=C
here=$PWD
out=$(cd "${1:?pass the replay directory}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" ../smoothness_k3_frontier_20261212/reflection.rs -o "$tmp/check"
"${build[@]}" mirrors.rs -o "$tmp/mirrors"
(cd "$out" && "$tmp/check" && "$tmp/mirrors")
cmp "$out/reflection.tsv" ../smoothness_k3_frontier_20261212/records/reflection.tsv
"${build[@]}" ../smoothness_k3_four_20261212/upper.rs -o "$tmp/upper"
ln -s "$here/../smoothness_k3_dictionary_20261211" "$tmp/"
for id in {0..21}; do
    dir="$out/signed-$id"
    mkdir -p "$dir" "$tmp/$id/records"
    ln -s "$out/top" "$dir/top"
    cp "$out/seeds/$id" "$tmp/$id/records/witness"
    (cd "$tmp/$id" && "$tmp/upper" "$dir" > "$dir/check.txt")
    printf 'seed %s ' "$id"
    head -n1 "$dir/check.txt"
done
(cd "$out" && sha256sum seeds/* signed-*/*.{txt,tsv}) > "$out/signed.sha256"
