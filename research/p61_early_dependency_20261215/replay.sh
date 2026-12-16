#!/usr/bin/env bash
# Finite combinatorial checks. No group operations or external services.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  rust=(--edition 2021 -D warnings -C overflow-checks=yes)
  cpp=(-std=c++20 -O2 -Wall -Wextra -Werror)
  if [[ "$mode" == optimized ]]; then
    rust+=(-O)
  else
    rust+=(-C debug-assertions=yes)
    cpp+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
  fi
  for unit in coding tiny pivot parity dual absent bounds; do
    if [[ -f "$unit.rs" ]]; then
      rustc "${rust[@]}" "$unit.rs" -o "$work/$unit"
    else
      g++ "${cpp[@]}" "$unit.cpp" -lgmpxx -lgmp -o "$work/$unit"
    fi
    (ulimit -v 1048576; timeout 90 "$work/$unit") > "$work/$unit.csv"
    cmp "$unit.csv" "$work/$unit.csv"
    echo "$mode $unit matched"
  done
done
