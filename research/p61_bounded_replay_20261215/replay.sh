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
  rustc "${rust[@]}" receipt.rs -o "$work/receipt"
  (ulimit -v 1048576; timeout 90 "$work/receipt")
  echo "$mode allocation receipt consistent"
  for check in order packed pages ledger; do
    if [[ "$check" == ledger ]]; then
      g++ "${cpp[@]}" ledger.cpp -lgmpxx -lgmp -o "$work/ledger"
    else
      rustc "${rust[@]}" "$check.rs" -o "$work/$check"
    fi
    if [[ "$check" == ledger ]]; then
      (ulimit -v 1048576; timeout 90 "$work/ledger" space) > "$work/memory.csv"
      cmp memory.csv "$work/memory.csv"
      echo "$mode memory matched"
    fi
    result=$check
    if [[ "$check" == ledger ]]; then result=deadline; fi
    (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/$result.csv"
    cmp "$result.csv" "$work/$result.csv"
    echo "$mode $result matched"
  done
done
