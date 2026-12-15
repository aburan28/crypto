#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
parent=../p61_batch_rank_20261215/ledger.csv
sha256sum -c - <<'PIN'
73a18a8f1bf872aa1ab0f09089551caad8065ba49010113c8473dc7e6fcb74b4  ../p61_batch_rank_20261215/ledger.csv
PIN
awk -F, '
  $1=="weighted" && $2=="direct_points" && $5==809998 {a=1}
  $1=="weighted" && $2=="anchor_points" && $3==7447 && $5==15114 {b=1}
  $1=="weighted" && $2=="all_tests" && $3==1 && $5==55463294 {c=1}
  END {exit !(a && b && c)}
' "$parent"
for mode in optimized checked; do
  flags=(--edition 2021 -D warnings -C overflow-checks=yes)
  if [[ "$mode" == optimized ]]; then
    flags+=(-O)
  else
    flags+=(-C debug-assertions=yes)
  fi
  for check in reuse stream ledger; do
    rustc "${flags[@]}" "$check.rs" -o "$work/$check"
    (ulimit -v 1048576; timeout 90 "$work/$check") > "$work/$check.csv"
    cmp "$check.csv" "$work/$check.csv"
    echo "$mode $check matched"
  done
done
