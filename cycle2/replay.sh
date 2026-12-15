#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
for program in network ports size local feedback shifts children verify
do
    python3 -B "$program.py" | diff -u "$program.txt" -
    printf '%s passed\n' "$program"
done
