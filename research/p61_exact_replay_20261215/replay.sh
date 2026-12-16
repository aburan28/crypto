#!/usr/bin/env bash
# Small deterministic controls. Does not instantiate the full inventory.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

check_output() {
  local expected=$1
  shift
  (ulimit -v 1048576; timeout 90 "$@") > "$work/$expected"
  cmp "$expected" "$work/$expected"
  echo "$mode $expected matched"
}

for mode in optimized checked; do
  rust=(--edition 2021 -D warnings -C overflow-checks=yes)
  cpp=(-std=c++20 -Wall -Wextra -Werror -O2)
  if [[ "$mode" == optimized ]]; then
    rust+=(-O)
  else
    rust+=(-C debug-assertions=yes)
    cpp+=(-fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS)
  fi
  for unit in inventory permuted space prices receipt; do
    rustc "${rust[@]}" "$unit.rs" -o "$work/$unit"
  done
  rustc "${rust[@]}" --test receipt.rs -o "$work/negative"
  g++ "${cpp[@]}" cost.cpp -lgmpxx -lgmp -o "$work/cost"
  check_output small.csv "$work/inventory"
  check_output medium.txt "$work/inventory" --medium
  check_output permuted-medium.txt "$work/permuted"
  check_output space.csv "$work/space"
  check_output cost.csv "$work/cost"
  check_output prices.csv "$work/prices"
  (ulimit -v 1048576; timeout 90 "$work/receipt"; timeout 90 "$work/negative")
done
