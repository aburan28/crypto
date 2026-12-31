#!/usr/bin/env bash
# Row 8 phase 2 launcher. Frozen by PROTOCOL_PHASE2.md / FROZEN_PHASE2.sha256.
# Run through: python3 tools/benchrec.py run <record> \
#   research/rho_audit_row8_20261231/launch_phase2.sh
set -euo pipefail
SRC=/tmp/claude-0/s/980096273447/scratchpad/row8/src
BIN=/tmp/claude-0/s/980096273447/scratchpad/row8/target/release
OUT="$(cd "$(dirname "$0")" && pwd)"
export ROW8_OPS="${ROW8_OPS:-20000}"
export ROW8_ID_PAIRS="${ROW8_ID_PAIRS:-20000}"
cd "$SRC"
taskset -c 2,3 "$BIN/row8_nagao" > "$OUT/nagao.jsonl"
echo "rows: $(wc -l < "$OUT/nagao.jsonl") nagao"
