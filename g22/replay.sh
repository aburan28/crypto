#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1
for name in algebra validation sampling audit panel22
do
    python3 -B "$name.py" | diff -u "$name.txt" -
    printf '%s passed\n' "$name"
done
