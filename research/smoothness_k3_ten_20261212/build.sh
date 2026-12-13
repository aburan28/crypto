#!/usr/bin/env bash
# Build only in the caller's private directory.
set -euo pipefail
tmp=$(cd "${1:?pass a build directory}" && pwd)
mkdir "$tmp/src"
for group in counts partition joint folded frontier; do
    p=smoothness_k3_${group}_20261212
    mkdir "$tmp/src/$p"
    cp "../$p"/*.rs "$tmp/src/$p/"
done
for f in reader codec; do
    patch --batch --fuzz=0 -d "$tmp/src" -p0 < "$f.patch"
done
for code in counts_20261212/verify frontier_20261212/select folded_20261212/fold; do
    src="$tmp/src/smoothness_k3_$code.rs"
    rustfmt --edition 2021 --check --config skip_children=true "$src"
    build=(rustc --edition=2021 -C overflow-checks=yes -O)
    "${build[@]}" --test "$src" -o "$tmp/tests"
    "$tmp/tests"
    "${build[@]}" "$src" -o "$tmp/${code##*/}"
done
