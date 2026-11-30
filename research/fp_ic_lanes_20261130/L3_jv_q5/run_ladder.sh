#!/bin/sh
# L3 ladder driver. One process, one thread (RAYON_NUM_THREADS=1), cells in sequence.
# Usage: sh run_ladder.sh   (from research/fp_ic_lanes_20261130/L3_jv_q5)
# Complete-DLP cells (relation oracle = MITM, charged C_trial per attempt) for q <= 151;
# C_trial / rho-only cells above.  Raw JSON lines in data/q<q>_s<seed>.jsonl.
set -u
export RAYON_NUM_THREADS=1
BIN=${BIN:-/tmp/L3/release/l3_jvq5}
run() { # q seed f4 rho dlp rhomax
  out=data/q$1_s$2.jsonl
  [ -s "$out" ] && grep -q cell_done "$out" && return 0
  rm -f "$out"
  timeout 14400 "$BIN" --q $1 --seed $2 --f4 $3 --rho $4 --dlp $5 --rho-max-ops $6 --replay 0 --out "$out" > /dev/null 2> "data/q$1_s$2.err" || echo "cell q=$1 s=$2 failed/timed out" >> data/FAILED.txt
}
# complete DLPs, several seeds at small q
for s in 1 2 3 4; do run 11 $s 8 24 1 2e8; done
for s in 1 2 3; do run 31 $s 8 24 1 2e8; done
for s in 1 2 3; do run 41 $s 8 24 1 2e8; done
for s in 1 2; do run 61 $s 8 24 1 2e8; done
for s in 1 2; do run 71 $s 8 24 1 2e8; done
for s in 1 2; do run 101 $s 8 24 1 2e8; done  # (first launch: s1 run by the earlier driver instance)
# q=131,151: complete DLP would take ~1 h and ~1.7 h of MITM-oracle time at 1 thread; run as model cells
run 131 1 8 24 0 2e9
run 151 1 8 24 0 2e9
# IC per-attempt cost + rho only (relation search modelled from calibrated census)
for q in 211 251 311 401 521 641 761 1021; do run $q 1 8 16 0 2e9; done
