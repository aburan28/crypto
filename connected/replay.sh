#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
for program in test_rolling cuts split_target splice updates audit
do
    python3 -B "$program.py" | diff -u "$program.txt" -
    printf '%s passed\n' "$program"
done
