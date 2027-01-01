#!/usr/bin/env bash
# Frozen launcher for research/split_dreg_pair_20261231.
# Invoked only through:
#   python3 tools/benchrec.py run benchmarks/records/20261231T1957Z-split-dreg-pair.json \
#       research/split_dreg_pair_20261231/run.sh
set -euo pipefail
cd "$(git rev-parse --show-toplevel 2>/dev/null || echo /home/user/crypto)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-/tmp/claude-0/s/980096273447/scratchpad/splitdreg}"
export RAYON_NUM_THREADS=2
BIN="$CARGO_TARGET_DIR/release/examples/split_dreg_pair_20261231"
OUT=research/split_dreg_pair_20261231/raw/panel.json
LOG=research/split_dreg_pair_20261231/raw/panel.log
"$BIN" 5d1e6a17c0de2026 3 "$OUT" 2>&1 | tee "$LOG"
