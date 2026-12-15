#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
for test_name in test_joint costs fingerprint audit
do
    python3 -B "$test_name.py" | diff -u "$test_name.txt" -
    printf '%s passed\n' "$test_name"
done
