#!/bin/zsh
# Driver for research/harvest_streaming_20261204: the canonical sequential
# reproduction of every result JSON here. Peak RSS comes from both
# /usr/bin/time -l (.time files) and the binary's getrusage field.
# Wall times are meaningless on a loaded host; addition counts are the metric.
set -u
ROOT=/Volumes/SSD990/llm/tmp/opencode/lead-streaming-harvest
OUT=$ROOT/research/harvest_streaming_20261204
BIN=$ROOT/target/release/tensor-harvest
S=/Volumes/SSD990/llm/tmp/opencode/harvest-scratch
mkdir -p $S
cd $ROOT
run() {
  local name=$1; shift
  echo "[$(date +%H:%M:%S)] start $name"
  /usr/bin/time -l $BIN --out $OUT/$name.json "$@" > $OUT/$name.stdout 2> $S/$name.time
  echo "[$(date +%H:%M:%S)] done  $name rc=$?"
}
# kill criterion (b): both joins against the legacy calibration rows
run regression_inmem  --bits 16,20,24,28,31 --m 4,6 --seeds 1,2,3 --join inmem
run regression_stream --bits 16,20,24,28,31 --m 4,6 --seeds 1,2,3 --join stream
python3 $OUT/compare_regression.py
# main runs (default join = stream, 64 buckets)
run m4_b33_34 --bits 33,34 --m 4 --seeds 1,2,3
run m4_b36    --bits 36 --m 4 --seeds 1,2,3
run m6_b36    --bits 36 --m 6 --seeds 1,2,3
run m4_b40    --bits 40 --m 4 --seeds 1,2,3
run m6_b40    --bits 40 --m 6 --seeds 1,2,3
run m4_b44    --bits 44 --m 4 --seeds 1
run m6_b44    --bits 44 --m 6 --seeds 1
# the original failure, on purpose (the X2 addendum's scenario)
run legacy_u8_b36 --bits 36 --m 4 --seeds 1 --legacy-u8-index
# dispersion: 20 independent target batches at the final J
run disp_m4 --bits 24,28,31 --m 4 --seeds 1 --batches 20
run disp_m6 --bits 24,28,31 --m 6 --seeds 1 --batches 20
python3 $OUT/analyze.py
