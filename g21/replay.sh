#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
for name in walk sample cuts seeds circuits budget panel21
do
    python3 -B "$name.py" | diff -u "$name.txt" -
    printf '%s passed\n' "$name"
done
