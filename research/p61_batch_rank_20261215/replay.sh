#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
sha256sum -c - <<'PARENTS'
8248ba6fd085fc8648fd171c216c177850b37929a0d3f92a2766e9b7fd544ff9  ../p61_interval_m7_20261215/ledger.csv
27a130cd57f75fc0b124b7f50d279e417a41876ea0276a211700916df79ee165  ../p61_chord_support_20261215/weights.csv
PARENTS
awk -F, '$1=="interval_scaled" && $2=="linear" && $14=="55463294" {seen=1} END {exit !seen}' ../p61_chord_support_20261215/weights.csv
for mode in optimized checked; do
  flags=(--edition 2021 -D warnings -C overflow-checks=yes)
  if [[ "$mode" == optimized ]]; then
    flags+=(-O)
  else
    flags+=(-C debug-assertions=yes)
  fi
  for check in coverage trees ledger; do
    rustc "${flags[@]}" "$check.rs" -o "$work/$check"
    (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/$check.csv"
    cmp "$check.csv" "$work/$check.csv"
    echo "$mode $check matched"
  done
done
