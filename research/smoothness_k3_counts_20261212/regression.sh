#!/usr/bin/env bash
# Pass the verifier and the absolute directory of the partition export.
set -euo pipefail
check=${1:?verifier}
base=${2:?parent directory}
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
(cd "$base" && sha256sum --quiet -c "$here/../smoothness_k3_partition_20261212/EXPORTS.sha256")
ln -s "$base/top" "$tmp/top"
cp "$base"/{12,23}-packing "$tmp/"
"$check" "$tmp" regression
for f in {12,23}-{packing,cases}.tsv; do cmp "$base/$f" "$tmp/$f"; done

# The first certificate alone handles the exact-four case. Split its domain
# on one paid class outside the mixed row universe and all forced pairs.
sed '/^$/q' "$base/12-packing" > "$tmp/first"
sed '1,/^$/d' "$base/12-packing" > "$tmp/rest"
sed '1s/$/ 16422/' "$tmp/first" > "$tmp/yes"
sed '1s/$/ -16422/' "$tmp/first" > "$tmp/no"
cat "$tmp/yes" "$tmp/no" "$tmp/rest" > "$tmp/12-packing"
"$check" "$tmp" regression > "$tmp/split"
grep -F 'leaves=436 ' "$tmp/split" | grep 'excluded=12 '
reject() {
    local expected=$1
    shift
    cat "$@" "$tmp/rest" > "$tmp/12-packing"
    if "$check" "$tmp" regression > "$tmp/output" 2> "$tmp/error"; then
        echo 'Incomplete ledger accepted' >&2
        exit 1
    fi
    grep -F "$expected case 4 pair" "$tmp/error"
}
reject incomplete "$tmp/yes"
reject incomplete "$tmp/no"
reject uncovered
echo 'Original ledgers and both branches passed. Each incomplete ledger failed as expected.'
