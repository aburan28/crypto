#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
fixture=../p61_residue_support_20261215/tiny.rs
echo "fd7b9fc6f701ffa8153db485eea057665eba13dedccac3de0c5b5c62cf40e981  $fixture" | sha256sum -c - >&2
sed '/^fn check(/,$d' "$fixture" > "$work/curves.rs"
cat curves.rs >> "$work/curves.rs"
for mode in optimized checked; do
    rust=(--edition=2021 -D warnings -C overflow-checks=yes)
    cpp=(-std=c++20 -O2 -Wall -Wextra -Werror)
    if [[ $mode == optimized ]]; then
        rust+=(-O)
    else
        rust+=(-C opt-level=1 -C debug-assertions=yes)
        cpp+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    rustc "${rust[@]}" tiny.rs -o "$work/tiny"
    rustc "${rust[@]}" "$work/curves.rs" -o "$work/curves"
    g++ "${cpp[@]}" bounds.cpp -lgmpxx -lgmp -o "$work/bounds"
    for name in tiny curves bounds; do
        (ulimit -v 2097152; timeout 180 "$work/$name") > "$work/$name.csv"
        cmp "$work/$name.csv" "$name.csv"
        echo "$mode $name matched"
    done
done
./panel.sh > "$work/panel.csv"
cmp "$work/panel.csv" panel.csv
echo 'Both independent replays match the registered panel result'
