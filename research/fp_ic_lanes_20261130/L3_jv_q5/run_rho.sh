#!/bin/sh
# Second pass: rho only (negation map, distinguished points, 32 targets x cell) on the identical curves
# (same seed => same curve, P, Q; the rho RNG differs from the first pass).  Output data_rho/.
set -u
export RAYON_NUM_THREADS=1
BIN=${BIN:-/tmp/L3/release/l3_jvq5}
for f in data/q*_s*.jsonl; do
  b=$(basename $f .jsonl); q=${b#q}; q=${q%%_s*}; s=${b##*_s}
  out=data_rho/$b.jsonl
  [ -s "$out" ] && grep -q cell_done "$out" && continue
  rm -f "$out"
  n=32; [ $q -ge 500 ] && n=16
  timeout 3600 "$BIN" --q $q --seed $s --rho $n --rho-only 1 --dlp 0 --rho-max-ops 4e9 --out "$out" > /dev/null 2> data_rho/$b.err || echo "rho cell $b failed" >> data_rho/FAILED.txt
done
