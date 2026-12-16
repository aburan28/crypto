#!/usr/bin/env bash
# Static finite controls and rational arithmetic. No benchmark or full table.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  flags=(--edition 2021 -D warnings -C overflow-checks=yes)
  cpp=(-std=c++20 -Wall -Wextra -Werror -O2)
  if [[ "$mode" == optimized ]]; then
    flags+=(-O)
  else
    flags+=(-C debug-assertions=yes)
    cpp+=(-fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS)
  fi
  for check in parity tiny bounds; do
    if [[ "$check" == bounds ]]; then
      g++ "${cpp[@]}" bounds.cpp -lgmpxx -lgmp -o "$work/bounds"
    else
      rustc "${flags[@]}" "$check.rs" -o "$work/$check"
    fi
    (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/$check.csv"
    cmp "$check.csv" "$work/$check.csv"
    echo "$mode $check matched"
  done
done
