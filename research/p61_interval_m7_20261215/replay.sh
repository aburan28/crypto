#!/usr/bin/env bash
# Three deterministic checks. No downloaded data, seeds or timing claims.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  flags=(-std=c++20 -Wall -Wextra -Werror -O2)
  if [[ $mode == checked ]]; then
    flags+=(-fsanitize=undefined -fno-sanitize-recover=all)
  fi
  for test in interval kernel ledger; do
    source=$test"_control.cpp"
    libs=()
    if [[ $test == ledger ]]; then
      source=interval_ledger.cpp
      libs=(-lgmpxx -lgmp)
    fi
    g++ "${flags[@]}" "$source" "${libs[@]}" -o "$work/$test"
    (ulimit -v 1048576; timeout 90 "$work/$test") > "$work/$test.csv"
    cmp "$test.csv" "$work/$test.csv"
    echo "$mode $test matched"
  done
done
