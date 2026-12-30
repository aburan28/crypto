#!/usr/bin/env bash
# Plan B rerun launcher (PROTOCOL.md §6-7).  Counted units are primary; wall
# times on this shared 4-vCPU host (L0) are secondary and unverified.
# At most 2 threads, pinned to CPUs 2,3 (another agent shares the host).
set -u
cd "$(dirname "$0")"
D="$PWD"
BIN="${GL_BIN:-/tmp/claude-0/s/980096273447/scratchpad/reruns/B/tgt/release/genus_ladder}"
PIN="taskset -c 2,3"
SEEDS_CURVES="--curve-seeds 8209=6/18/23,16411=8/27/43,32771=8/16/31"
COMMON="--genera 3 --curves 3 --cc 2.0 --max-h 8 --threads 2 --rho-cap 3e7 --seed-search 600 --max-trials 2e8"
CAP=4500   # 75 minutes, PROTOCOL.md §7
T0=$(date +%s)
left() { echo $(( CAP - ( $(date +%s) - T0 ) )); }
log() { echo "[$(date -u +%H:%M:%S) left=$(left)s] $*" | tee -a "$D/launch.log"; }

cell() { # cell <tag> <primes> <arms> <seeds> <law>
  local tag=$1 primes=$2 arms=$3 seeds=$4 law=$5
  local out="$D/$tag.jsonl"
  if [ "$(left)" -le 0 ]; then
    log "SKIP $tag: wall-clock cap reached (not attempted)"
    echo "$tag not_attempted wall_cap" >> "$D/not_attempted.txt"
    return 0
  fi
  log "RUN $tag primes=$primes arms=$arms seeds=$seeds law=$law"
  $PIN "$BIN" run --primes "$primes" --arms "$arms" --seeds "$seeds" \
    --group-law "$law" $SEEDS_CURVES $COMMON --out "$out" \
    >> "$D/launch.log" 2>&1
  log "DONE $tag rc=$? lines=$(wc -l < "$out" 2>/dev/null || echo 0)"
}

log "binary $BIN sha256 $(sha256sum "$BIN" | cut -d' ' -f1)"

# ── phase 0: identity control (PROTOCOL.md §5 IC1, §6) ──────────────────
cell phase0_R_cantor  8209,16411 R 2 cantor
cell phase0_R_fast    8209,16411 R 2 fast
cell phase0_c_cantor  8209,16411 c 2 cantor
cell phase0_c_fast    8209,16411 c 2 fast
python3 "$D/identity_check.py" "$D" 2>&1 | tee -a "$D/launch.log"

# ── phase 1: exact repricing (step 1, the decisive reading) ─────────────
python3 "$D/reprice.py" "$D" 2>&1 | tee -a "$D/launch.log"

# ── phase 2: measured rho under both laws ───────────────────────────────
cell phase2_R_fast_8209    8209  R 20 fast
cell phase2_R_cantor_8209  8209  R 20 cantor
cell phase2_R_fast_16411   16411 R 20 fast
cell phase2_R_cantor_16411 16411 R 20 cantor
cell phase2_R_fast_32771   32771 R 20 fast
cell phase2_R_cantor_32771 32771 R 20 cantor

# ── phase 3: IC arms under both laws ────────────────────────────────────
cell phase3_c_fast_8209    8209  c 4 fast
cell phase3_c_cantor_8209  8209  c 4 cantor
cell phase3_c_fast_16411   16411 c 4 fast
cell phase3_c_cantor_16411 16411 c 4 cantor
cell phase3_c_fast_32771   32771 c 4 fast
cell phase3_c_cantor_32771 32771 c 4 cantor

log "launcher finished"
