#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1
for name in exact31 pairs31 cycles31 panel31
do
    python3 -B "$name.py" | diff -u "$name.txt" -
    printf '%s passed\n' "$name"
done
