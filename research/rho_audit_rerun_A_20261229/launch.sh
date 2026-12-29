#!/usr/bin/env bash
# Plan A measurement launcher (run only through: python3 tools/benchrec.py run
# benchmarks/records/20261127T0609Z-rho-audit-rerun-multitarget-row32.json -- bash <this>)
set -euo pipefail
cd "$(dirname "$0")"
export MTBIN=/tmp/claude-0/s/980096273447/scratchpad/reruns/A/tgt/release/mt_fieldops
export PIN=2
sha256sum "$MTBIN"
echo "== phase repro =="
python3 run.py repro
echo "== phase smoke =="
REPEATS=1 python3 run.py smoke
echo "== phase main =="
REPEATS=3 python3 run.py main
echo "== analyse =="
python3 analyze.py
