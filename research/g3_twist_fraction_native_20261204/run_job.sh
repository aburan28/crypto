#!/bin/sh
# One protocol job: run_job.sh ARM P SEED (called by run_all.sh).
set -u
cd "$(dirname "$0")"
B="${G3CHI18:-native/target/release/g3chi18}"
F=../g3_affine_twist_20261121/formulas
arm=$1; p=$2; seed=$3
echo "start $arm $p $seed $(date -u +%FT%TZ)" >> data/run.log
if [ "$arm" = main ]; then
  "$B" main "$F" "$p" 200 "$seed" 10 "data/main_p${p}_s${seed}.jsonl"; rc=$?
else
  "$B" control "$F" "$p" 6 "$seed" "data/control_p${p}_s${seed}.jsonl"; rc=$?
fi
echo "end $arm $p $seed rc=$rc $(date -u +%FT%TZ)" >> data/run.log
