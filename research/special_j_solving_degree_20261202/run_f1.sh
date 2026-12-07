#!/usr/bin/env bash
# Amendment 1 follow-up: one process per draw (SPECIALJ_DRAW_FROM=d, draws=d+1).
#   run_f1.sh CMAX d1 d2 ...
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=$HERE/tool/target/release/special_j_degree
R=$HERE/runs_f1
mkdir -p "$R"
export RAYON_NUM_THREADS=4
C=$1; shift
for d in "$@"; do
  s=$(date +%s)
  SPECIALJ_DRAW_FROM=$d prlimit --as=8000000000 timeout 600 "$BIN" 20261202 $((d+1)) "4:3:3" "$C" 90 > "$R/F1_c${C}_d$d.jsonl" 2> "$R/F1_c${C}_d$d.log"
  echo "F1 cmax=$C draw=$d exit $? after $(( $(date +%s) - s )) s" | tee -a "$R/queue.log"
done
