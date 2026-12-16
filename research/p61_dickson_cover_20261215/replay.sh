#!/usr/bin/env bash
# Finite deterministic identity checks. No inputs, network or stored tables.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for mode in optimized checked; do
  flags=(--edition=2021 -D warnings -C overflow-checks=yes)
  if [[ "$mode" = optimized ]]; then
    flags+=(-O)
  else
    flags+=(-C debug-assertions=yes -C opt-level=1)
  fi
  for name in density tiny directory frontier cost; do
    rustc "${flags[@]}" "$name.rs" -o "$work/$name"
    (ulimit -v 2097152; timeout 180 "$work/$name") > "$work/$name.csv"
    cmp "$work/$name.csv" "$name.csv"
    echo "$mode $name matched"
  done
done
