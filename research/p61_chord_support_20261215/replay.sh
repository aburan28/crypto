#!/usr/bin/env bash
# Static toy checks and symbolic arithmetic only.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  flags=(-std=c++20 -O2 -Wall -Wextra -Werror)
  if [[ $mode == checked ]]; then
    flags+=(-fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS)
  fi
  for test in support_control witness_control weights; do
    libs=()
    if [[ $test == weights ]]; then libs+=(-lgmpxx -lgmp); fi
    g++ "${flags[@]}" "$test.cpp" "${libs[@]}" -o "$work/$test"
    (ulimit -v 1048576; timeout 90 "$work/$test") > "$work/$test.csv"
    cmp "$test.csv" "$work/$test.csv"
    echo "$mode $test matched"
  done
done
