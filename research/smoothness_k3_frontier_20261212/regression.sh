#!/usr/bin/env bash
# Run from the study directory. Argument is a regenerated export from #7958.
set -euo pipefail
export LC_ALL=C
here=$PWD
base=$(cd "${1:?pass the counts export directory}" && pwd)
previous=../smoothness_k3_counts_20261212
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
(cd "$base" && sha256sum --quiet -c "$here/$previous/EXPORTS.sha256")
(cd "$base/base" && sha256sum --quiet -c "$here/../smoothness_k3_partition_20261212/EXPORTS.sha256")
(cd "$base/top" && sha256sum --quiet -c "$here/../smoothness_k3_top_20261212/EXPORTS.sha256")

build=(rustc --edition=2021 -O -C overflow-checks=yes)
"${build[@]}" --test select.rs -o "$tmp/tests"
"$tmp/tests"
"${build[@]}" select.rs -o "$tmp/select"
"${build[@]}" "$previous/verify.rs" -o "$tmp/check"
cd "$tmp"
ln -s "$base/top" .
cp "$base/active-mixed" .
for t in 12 23; do
    file="$base/base/$t-packing"
    cat "$file" "$file" > double
    ./select "$t" double "$t-packing"
    cmp "$file" "$t-packing"
done
./check . regression
for t in 12 23; do
    for suffix in cases.tsv packing.tsv; do
        cmp "$t-$suffix" "$base/base/$t-$suffix"
    done
done
# The 22-zero implication deliberately leaves 96 choices undecided.
# Reusing it by itself must fail as an unrestricted count exclusion.
if ./select 22 "$base/boundary" forbidden > out 2> err; then
    echo 'Incorrectly accepted an incomplete proof' >&2
    exit 1
fi
grep -F 'missing=96' out
grep -q 'missing partitions' err
test ! -e forbidden
echo 'Earlier ledgers reproduced. The boundary alone failed the unrestricted test as required.'
