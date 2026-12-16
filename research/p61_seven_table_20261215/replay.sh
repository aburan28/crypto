#!/usr/bin/env bash
# Offline algebra checks, no repository checkout required.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  rust=(--edition 2021 -D warnings -C overflow-checks=yes)
  cpp=(-std=c++20 -Wall -Wextra -Werror -O2)
  if [[ "$mode" == optimized ]]; then
    rust+=(-O)
  else
    rust+=(-C debug-assertions=yes)
    cpp+=(-fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS)
  fi
  for check in tiny ledger tails; do
    if [[ "$check" != tiny ]]; then
      g++ "${cpp[@]}" "$check.cpp" -lgmpxx -lgmp -o "$work/$check"
    else
      rustc "${rust[@]}" "$check.rs" -o "$work/$check"
    fi
    if [[ "$check" == ledger ]]; then
      (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/budget.csv" 2> "$work/support.txt"
      cmp budget.csv "$work/budget.csv"
      cmp support.txt "$work/support.txt"
    else
      (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/$check.csv"
      cmp "$check.csv" "$work/$check.csv"
    fi
    echo "$mode $check matched"
  done
done
