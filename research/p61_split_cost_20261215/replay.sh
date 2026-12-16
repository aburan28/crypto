#!/usr/bin/env bash
# Standalone symbolic ledger and exhaustive small finite controls.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  flags=(--edition 2021 -D warnings -C overflow-checks=yes)
  if [[ "$mode" == optimized ]]; then
    flags+=(-O)
  else
    flags+=(-C debug-assertions=yes)
  fi
  for check in packing routing sumsets bounds; do
    rustc "${flags[@]}" "$check.rs" -o "$work/$check"
    (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/$check.csv"
    cmp "$check.csv" "$work/$check.csv"
    echo "$mode $check matched"
  done
done
