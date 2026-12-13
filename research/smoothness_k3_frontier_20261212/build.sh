#!/usr/bin/env bash
# Compile the published integer reader for nonzero thresholds (11,12)
# at mixed counts (4,>=5), and the common zero threshold 22.
set -euo pipefail
dir=${1:?pass a fresh build directory}
mkdir -p "$dir/src"
prior=../smoothness_k3_counts_20261212
for f in boundary families forest thirds; do
    ln -s "$PWD/$prior/$f.rs" "$dir/src/"
done
ln -s "$PWD/../smoothness_k3_joint_20261212" "$dir/"
sed 's@#\[path = "../smoothness_k3_partition_20261212/disjunction.rs"\]@#[path = "disjunction.rs"]@' \
    "$prior/verify.rs" > "$dir/src/verify.rs"
patch --fuzz=0 -o "$dir/src/disjunction.rs" ../smoothness_k3_partition_20261212/disjunction.rs < threshold.patch
build=(rustc --edition=2021 -C overflow-checks=yes -O)
"${build[@]}" --test "$dir/src/verify.rs" -o "$dir/tests"
"$dir/tests"
"${build[@]}" "$dir/src/verify.rs" -o "$dir/check"
