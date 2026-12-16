#!/usr/bin/env bash
# Reuse the signed-polynomial reader unchanged for every conditional optimum.
set -euo pipefail
export LC_ALL=C
here=$PWD
out=$(cd "$1" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustc --edition=2021 -O -C overflow-checks=yes ../smoothness_k3_four_20261212/upper.rs -o "$tmp/upper"
ln -s "$here/../smoothness_k3_dictionary_20261211" "$tmp/"
for id in {0..5}; do
    dir="$out/repaired-$id"
    mkdir -p "$dir" "$tmp/$id/records"
    ln -s "$out/top" "$dir/top"
    {
        sed -n "$((id+1))p" "$out/cores" | tr ' ' '\n'
        sed -n "$((id+2))p" "$out/repairs.tsv" | cut -f4
    } > "$tmp/$id/records/witness"
    cp "$tmp/$id/records/witness" "$dir/witness"
    (cd "$tmp/$id" && "$tmp/upper" "$dir" > "$dir/check.txt")
    printf 'subset %s ' "$id"
    head -n1 "$dir/check.txt"
done
(cd "$out" && sha256sum repaired-*/*.{txt,tsv} repaired-*/witness) > "$out/signed.sha256"
