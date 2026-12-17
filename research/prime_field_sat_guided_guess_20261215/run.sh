#!/usr/bin/env bash
# Runs the SAT-guided guessing study (PROTOCOL.md) on every frozen system.
# Thin orchestration only; the measurement is the Rust example.
#   run.sh <prime_field_sat_cnf binary> <study-dir> [jobs]
# Writes <study-dir>/raw/<system>.json (one record per system) and the SAT
# probe files (CNF, partial proof, kissat log) under <study-dir>/probe/,
# which are not committed (sizes and hashes are in the records' logs).
set -euo pipefail
bin=$1; dir=$2; jobs=${3:-4}
mkdir -p "$dir/raw" "$dir/probe"
export bin dir
one() {
  n=$1
  if [ -s "$dir/raw/$n.json" ]; then echo "skip $n"; return 0; fi
  exp compute -- "$bin" guess "$n" "$dir/raw/$n.json" 1800 >"$dir/probe/$n.run.log" 2>&1
  echo "done $n"
}
export -f one
# Families in the order of the protocol: T, A, then B by increasing p.
{
  echo toy_p17_sat; echo toy_p17_unsat
  for b in 16 20 24; do for k in 01 02 03 04; do echo "s3_fb6_b${b}_k${k}"; done; done
  for p in 1021 4093 16381 65521; do
    if [ "$p" = 1021 ] || [ "$p" = 4093 ]; then cs="1 2"; else cs=1; fi
    for c in $cs; do for t in 1 2 3 4; do echo "s4_interval_p${p}_cs${c}_ts${t}"; done; done
  done
} | xargs -P "$jobs" -n 1 bash -c 'one "$0"'
echo all-done
