#!/usr/bin/env bash
# Six deterministic finite checks. No target data or network.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
sed '/^fn unit(/,$d; /^use std::collections/d; /^type Poly/d' span.rs > "$work/products.rs"
cat products.rs >> "$work/products.rs"
for mode in optimized checked; do
    rs=(--edition=2021 -C overflow-checks=yes -D warnings -O)
    cpp=(-std=c++20 -Wall -Wextra -Werror -O3)
    if [[ "$mode" == checked ]]; then
        rs+=(-C debug-assertions=yes)
        cpp+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    rustc "${rs[@]}" span.rs -o "$work/span"
    rustc "${rs[@]}" -A dead-code "$work/products.rs" -o "$work/products"
    rustc "${rs[@]}" bounds.rs -o "$work/bounds"
    g++ "${cpp[@]}" orders.cpp -lcrypto -o "$work/orders"
    g++ "${cpp[@]}" moments.cpp -o "$work/moments"
    g++ "${cpp[@]}" slopes.cpp -o "$work/slopes"
    for name in orders moments span bounds products slopes; do
        (ulimit -v 2097152; timeout 180 "$work/$name") > "$work/$name.csv"
        cmp "$name.csv" "$work/$name.csv"
        echo "$mode $name matched"
    done
done
