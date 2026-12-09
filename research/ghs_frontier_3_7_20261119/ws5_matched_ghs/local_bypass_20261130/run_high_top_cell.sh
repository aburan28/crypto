#!/usr/bin/env bash
set -euo pipefail

if test "$#" -ne 2; then
  echo "usage: run_high_top_cell.sh Q SEED" >&2
  exit 64
fi

q="$1"
seed="$2"
case "$q" in
  2097091) deadline_seconds=7200 ;;
  4194271) deadline_seconds=10800 ;;
  *) echo "run_high_top_cell.sh: q=$q is outside the frozen schedule" >&2; exit 64 ;;
esac
case "$seed" in
  1|2|3) ;;
  *) echo "run_high_top_cell.sh: seed=$seed is outside the frozen schedule" >&2; exit 64 ;;
esac

root="$(git rev-parse --show-toplevel)"
evidence_rel="research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130"
evidence="$root/$evidence_rel"
runner="$evidence/ghs-strong-rho"
checker="$evidence/ghs-local-cell-check"
output="$evidence/q${q}_s${seed}_primary_high_top.jsonl"
stderr="$evidence/q${q}_s${seed}_primary_high_top.stderr"
conditions="$evidence/q${q}_s${seed}_primary_high_top.isolation.jsonl"
validation="$evidence/q${q}_s${seed}_primary_high_top.validation.json"
status="$evidence/q${q}_s${seed}_primary_high_top.exit-status.txt"

expected_binary="8d22ab667eb76d55bd6e7133ecb969319d61c72a2e2f1acbf64bedf4fd5e4e57"
test "$(sha256sum "$runner" | awk '{print $1}')" = "$expected_binary"
test -x "$checker"
"$root/scripts/checkpoint.sh" gate

if test -e "$output"; then
  if "$checker" "$output" "$q" "$seed" > "$validation"; then
    echo "run_high_top_cell.sh: reusing validated q=$q seed=$seed" >&2
    exit 0
  fi
  echo "run_high_top_cell.sh: refusing to overwrite incomplete/invalid $output" >&2
  exit 65
fi

: > "$stderr"
: > "$conditions"
set +e
python3 "$root/tools/isolated_bench.py" run \
  --cpus 2 \
  --out "$conditions" \
  --label "restricted-ghs-q${q}-s${seed}" \
  -- timeout --signal=TERM --kill-after=30s "${deadline_seconds}s" \
  "$runner" run "$q" "$seed" 0 3 ic-repeat strong-b8-mul5-walker-table \
  > "$output" 2> "$stderr"
run_status=$?
set -e
printf '%s\n' "$run_status" > "$status"
if test "$run_status" -ne 0; then
  exit "$run_status"
fi
"$checker" "$output" "$q" "$seed" > "$validation"
