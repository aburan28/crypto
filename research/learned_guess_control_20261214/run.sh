#!/usr/bin/env bash
# Learnability control for the variable to guess (PROTOCOL.md).  Thin
# orchestration only: every computation is examples/dreg_ladder (draws) and
# examples/dreg_guess_learn (measurement table, fit, scoring).
#
#   research/learned_guess_control_20261214/run.sh step
#
# step = replay | gen | measure | score
set -euo pipefail
STEP=${1:?step}
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
BIN=$REPO/target/release/examples
D=$HERE/draws
mkdir -p "$D"
# One thread per solver run; the closure honours RAYON_NUM_THREADS.
export RAYON_NUM_THREADS=1 F4_F2_MAX_ROWS=50000000 F4_F2_MAX_COLS=50000000
FROZEN=research/dreg_closure_driver_20261016/draws/m4-11-5.jsonl
LADDER="$BIN/dreg_ladder --m 4 --cells 11:5:3 --ffd-max 3 --seed 20261017 --shard 0/1"
# Fields that must replay exactly (everything except elapsed time).
strip() { sed -E 's/,"secs":[0-9.]+//'; }

case "$STEP" in
replay)
  exp compute -- $LADDER --first-draw 0 --max-draws 144 > "$D/replay-0-143.jsonl"
  if diff <(strip < "$REPO/$FROZEN") <(strip < "$D/replay-0-143.jsonl") > "$D/replay.diff"; then
    echo "replay: draws 0..143 identical to $FROZEN" | tee "$D/replay.verdict"
  else
    echo "replay: FAILED, see draws/replay.diff" | tee "$D/replay.verdict"; exit 1
  fi
  ;;
gen)
  [ -s "$D/replay.verdict" ] && grep -q identical "$D/replay.verdict" || { echo "run replay first"; exit 1; }
  exp compute -- $LADDER --first-draw 144 --max-draws 2000 > "$D/continuation-144.jsonl" 2> "$D/continuation-144.log"
  grep '"kind":"at_least"' "$D/continuation-144.jsonl" | head -16 > "$D/unsat-continuation.jsonl"
  # Training = the 4 committed + the first 8 unsatisfiable of the continuation; held-out = the next 8.
  grep '"kind":"at_least"' "$REPO/$FROZEN" > "$D/unsat-committed.jsonl"
  head -8 "$D/unsat-continuation.jsonl" > "$D/train-part.jsonl"
  sed -n '9,16p' "$D/unsat-continuation.jsonl" > "$D/heldout-part.jsonl"
  cat "$D/unsat-committed.jsonl" "$D/train-part.jsonl" > "$D/train-all.jsonl"
  wc -l "$D/train-all.jsonl" "$D/heldout-part.jsonl"
  ;;
measure)
  [ -s "$HERE/rows.jsonl" ] && { echo "rows.jsonl exists; refusing to overwrite"; exit 1; }
  : > "$D/cases.tsv"
  for s in train heldout; do
    if [ "$s" = train ]; then f=$D/train-all.jsonl; else f=$D/heldout-part.jsonl; fi
    for k in $(grep -o '"draw":[0-9]*' "$f" | cut -d: -f2); do printf '%s %s %s\n' "$k" "$f" "$s" >> "$D/cases.tsv"; done
  done
  # Up to four concurrent single-threaded processes, one draw each.
  n=0
  while read -r k f s; do
    ( "$BIN/dreg_guess_learn" measure --file "$f" --draw "$k" | sed "s/^{/{\"split\":\"$s\",/" > "$HERE/rows.d$k.part" ) &
    n=$((n + 1))
    if [ $((n % 4)) -eq 0 ]; then wait; fi
  done < "$D/cases.tsv"
  wait
  cat $(ls "$HERE"/rows.d*.part | sort -t d -k2 -n) > "$HERE/rows.jsonl"
  rm "$HERE"/rows.d*.part
  wc -l "$HERE/rows.jsonl"
  ;;
score)
  H=$(grep -o '"draw":[0-9]*' "$D/heldout-part.jsonl" | cut -d: -f2 | paste -sd, -)
  SH=$(grep -o '"shuffle_seed_u64_hex": "[0-9a-f]*"' "$HERE/seed-manifest.json" | grep -o '[0-9a-f]\{16\}')
  "$BIN/dreg_guess_learn" score --table "$HERE/rows.jsonl" --heldout "$H" --shuffle-seed "0x$SH" \
    | tee "$HERE/score-output.txt"
  ;;
*) echo "unknown step $STEP"; exit 2;;
esac
