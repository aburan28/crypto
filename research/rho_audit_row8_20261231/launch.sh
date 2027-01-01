#!/usr/bin/env bash
# Row 8 phase 1 launcher. Frozen by PROTOCOL.md / FROZEN.sha256.
# Run through: python3 tools/benchrec.py run \
#   benchmarks/records/20261231T0104Z-rho-audit-row8-genus6-10.json \
#   research/rho_audit_row8_20261231/launch.sh
set -euo pipefail
SRC=/tmp/claude-0/s/980096273447/scratchpad/row8/src
BIN=/tmp/claude-0/s/980096273447/scratchpad/row8/target/release
OUT="$(cd "$(dirname "$0")" && pwd)"
export ROW8_OPS="${ROW8_OPS:-20000}"
cd "$SRC"
taskset -c 2,3 "$BIN/row8_cantor_profile" > "$OUT/profile.jsonl"
taskset -c 2,3 "$BIN/row8_fast_anchor"   > "$OUT/anchor.jsonl"
echo "rows: $(wc -l < "$OUT/profile.jsonl") profile, $(wc -l < "$OUT/anchor.jsonl") anchor"
