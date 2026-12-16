#!/usr/bin/env bash
set -uo pipefail
cd "/home/adamburan/work/crypto-msolve-model-sweep-20261215/research/prime_field_msolve_model_sweep_20261215"
for inst in P1 B3 B4 B6 B8 P2 P3 P4 P5 fixture; do
  mkdir -p run-20261215T1900Z/msolve/$inst
  for f in inputs/$inst/*.ms; do
    bash run_one.sh "$f" run-20261215T1900Z/msolve/$inst 1800 sweep_t1
  done
done
echo SWEEP_DONE
