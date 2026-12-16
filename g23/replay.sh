#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1
for name in graph23 flow23 moments23 audit23 mask23 panel23
do
    python3 -B "$name.py" | diff -u "$name.txt" -
    printf '%s passed\n' "$name"
done
