#!/usr/bin/env bash
# run_microprof.sh — the descent round's replay micro-profile (DEV, not frozen).
#
# Runs the l1c1 arm (the E2E descent measurement's arm) on dev targets with
# the nagao-early-abort lane's NAGAO_PROF instrumentation + the per-kind
# replay-tally extension, to split the replay's priced work into the
# symbolic/matrix-build share (WordOp-family) and the reduction share
# (FieldMul/FieldAdd — row_ops charges one mul + one add per row operation).
#
# The descent stream (dexact.jsonl + quotient.json + pipeline.summary.json)
# comes from the dev-c3 K-arm outputs: every round's identity gates verified
# the dexact/quotient are byte-identical across the lane's arms (STICK, W8,
# SHAREDBFAST all preserve them), so this is the run-1 shared descent stream.
#
# Usage: bash run_microprof.sh IDX...   (e.g. bash run_microprof.sh 0 1)
set -uo pipefail
DD=/home/adamburan/work/scratch-cuberoot/descdev
BIN=$DD/mini23/../cargo-target/release/l1c1_cost
BIN=$DD/cargo-target/release/l1c1_cost
S1=/home/adamburan/work/scratch-cuberoot/s1
SRC=/home/adamburan/work/scratch-cuberoot/dev-c3
GEN=$S1/bin/fresh-scaling-gen
NONCE=$(sed -n 's/^nonce=//p' /home/adamburan/work/wt-cuberoot-goal3/research/extension_ic_graph_20261115/leads-20261118/l1c1-cost/runs/nonce.txt)
[ -x "$BIN" ] || { echo "STOP: binary missing ($BIN)"; exit 1; }
mkdir -p "$DD/runs"
for i in "$@"; do
  id=$(printf %04d "$i")
  R="$DD/runs/t$id"; mkdir -p "$R"
  for ext in prof.jsonl det.json time.json log; do rm -f -- "$R/arm.$ext" "$R/prof.jsonl"; done
  O="$SRC/t$id/K"
  if [ ! -f "$O/dexact.jsonl" ]; then
    O2="/home/adamburan/work/scratch-cuberoot/dev-c2/t$id/K"
    [ -f "$O2/dexact.jsonl" ] && O="$O2"
  fi
  [ -f "$O/dexact.jsonl" ] || { echo "STOP: stream missing for t$id"; exit 1; }
  cp "$O/pipeline.summary.json" "$O/quotient.json" "$O/dexact.jsonl" "$R/"
  pub="$S1/targets/p1009/public-$id/public.json"
  cs=$("$GEN" seed --nonce "$NONCE" --p 1009 --index "$i" --role l1c1-collect) || { echo "seed failed t$id"; exit 1; }
  NAGAO_PROF="$R/prof.jsonl" "$BIN" arm "$pub" "$cs" "$cs" 8192 - "$R" l1c1 1 "$R/arm" > "$R/arm.log" 2>&1 \
    || { echo "ARM FAILED t$id (see $R/arm.log)"; tail -5 "$R/arm.log"; exit 1; }
  echo "t$id: $(wc -l < "$R/prof.jsonl") residuals profiled"
done