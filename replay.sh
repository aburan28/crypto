#!/usr/bin/env bash
# Run via exp compute -- bash replay.sh
set -euo pipefail
cd "$(dirname "$0")"
for case_name in counts rectangles conditioning reuse translates seed checks audit
do
    python3 -B "$case_name.py" | diff -u "$case_name.txt" -
    printf '%s passed\n' "$case_name"
done
