#!/usr/bin/env bash
# Runs the frozen panel (PROTOCOL.md). Each process is bounded by timeout 600.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=$HERE/tool/target/release/special_j_degree
R=$HERE/runs
export RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-4}
one() { # name draws cells [planted]
  local name=$1; shift
  local s; s=$(date +%s)
  prlimit --as=8000000000 timeout 600 "$BIN" 20261202 "$@" 10 120 > "$R/$name.jsonl" 2> "$R/$name.log"
  echo "$name exit $? after $(( $(date +%s) - s )) s" | tee -a "$R/queue.log"
}
one A1 6 "2:2:7"
one B1 6 "3:2:3"
one C1 6 "4:2:2"
one P  2 "2:2:5" planted
one A2 2 "2:8:8"
one B2 2 "3:4:4"
one C2 1 "4:3:3"
