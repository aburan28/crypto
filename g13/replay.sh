#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for testname in checks spectral ranks approx audit
do
    python3 -B "$testname.py" | diff -u "$testname.txt" -
    printf '%s passed\n' "$testname"
done
