#!/usr/bin/env bash
# Exact integer checks only. No group operations or external services.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  flags=(-std=c++20 -O2 -Wall -Wextra -Werror)
  if [[ "$mode" = checked ]]; then
    flags+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
  fi
  for unit in integral grid width schedule; do
    g++ "${flags[@]}" "$unit.cpp" -lgmpxx -lgmp -o "$work/$unit"
    (cd "$work"; ulimit -v 1048576; timeout 90 "./$unit") > "$work/$unit.csv"
    cmp "$work/$unit.csv" "$unit.csv"
    echo "$mode $unit matched"
  done
done
