#!/usr/bin/env bash
# Only fixed mathematical tests. No queries or network access.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
fixture=../p61_dickson_m7_20261127/p61_audit.rs
echo "925fb43ca9b2f905c14eda697d5a9afe27a7c767bc43e4bbbbfc2af945558314  $fixture" | sha256sum -c - >&2
sed '/^fn main()/,$d' "$fixture" > "$work/check.rs"
cat oriented.rs >> "$work/check.rs"
rustc --edition 2021 -O -C overflow-checks=yes -D warnings -A dead-code "$work/check.rs" -o "$work/check"
(ulimit -v 2097152; timeout 180 "$work/check") > "$work/oriented.csv"
cmp "$work/oriented.csv" spectrum.csv
echo 'independent torus spectrum matched'
for mode in optimized checked; do
  flags=(-std=c++20 -O2 -Wall -Wextra -Werror)
  if [[ "$mode" = checked ]]; then
    flags+=(-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
  fi
  for unit in quadratic tiny shapes bounds; do
    libs=()
    dest=$unit
    case $unit in
      quadratic) libs=(-lcrypto); dest=spectrum;;
      shapes|bounds) libs=(-lgmpxx -lgmp);;
    esac
    g++ "${flags[@]}" "$unit.cpp" "${libs[@]}" -o "$work/$unit"
    (cd "$work"; ulimit -v 2097152; timeout 180 "./$unit") > "$work/$dest.csv"
    cmp "$work/$dest.csv" "$dest.csv"
    echo "$mode $unit matched"
  done
done
