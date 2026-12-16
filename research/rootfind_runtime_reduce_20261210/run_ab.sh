#!/usr/bin/env bash
# Interleaved ABAB paired A/B of the p31 full-method pipeline:
#   arm v1 = rootfind-floor-batch-v1:m=3 + walk-prime-batch-8 (incumbent)
#   arm v2 = rootfind-floor-batch-v2:m=3,threads=8 + walk-prime-batch-256
# Both arms: frozen p31 control, factor base A=640, incremental-gauss,
# one target per repeat, seed 20261126, rho column off (component scope).
# Writes one JSON per arm per round under results/ and a summary CSV.
# Run under tools/isolated_bench.py so the record carries the conditions.
set -euo pipefail
cd "$(dirname "$0")/../.."
rootalot="${OUTDIR:-research/rootfind_runtime_reduce_20261210/results}"
mkdir -p "$rootalot"
ic=./target/release/ic
# Optional pinning: TASKSET="2-11" prefixes every run with taskset -c.
ts=()
[ -n "${TASKSET:-}" ] && ts=(taskset -c "$TASKSET")
common=(--bits 31 --family p31-subexp
        --factor-base prime-abscissa:size=640
        --linalg incremental-gauss
        --max-trials 5000000 --solver-budget-seconds 0
        --rho-runs 0 --repeats "${REPEATS:-5}" --seed 20261126)
rounds="${ROUNDS:-5}"
for r in $(seq 1 "$rounds"); do
  for arm in v1 v2; do
    if [ "$arm" = v1 ]; then
      oracle="rootfind-floor-batch-v1:m=3"
      targets="walk-prime-batch-8"
    else
      oracle="rootfind-floor-batch-v2:m=3,threads=${THREADS:-8}"
      targets="walk-prime-batch-256"
    fi
    out="$rootalot/round$r-$arm.json"
    [ -e "$out" ] && { echo "refusing to overwrite $out" >&2; exit 1; }
    "${ts[@]}" "$ic" bench "${common[@]}" --oracle "$oracle" --targets "$targets" \
      --json --out "$out" >"$rootalot/round$r-$arm.log" 2>&1
    echo "round $r arm $arm done"
  done
done
# Summary CSV for chart.rs: phase medians and per-round full-method walls.
# The measurement is the Rust harness's (ic bench); jq/awk only reshape it.
med5() { sort -n | sed -n 3p; }
{
  echo "# phase,arm,phase name,median ms"
  for arm in v1 v2; do
    for phase in prepare relations linear_algebra full_method; do
      case $phase in
        prepare) key='.rows[0].decomposition.setup.wall_ns/1e6' ;;
        relations) key='.rows[0].decomposition.cost.wall_ns/1e6' ;;
        linear_algebra) key='.rows[0].linear_algebra.cost.wall_ns/1e6' ;;
        full_method) key='.rows[0].wall_seconds*1000' ;;
      esac
      vals=$(for f in "$rootalot"/round*-"$arm".json; do
        jq -r "$key" "$f"
      done | med5)
      printf 'phase,%s,%s,%s\n' "$arm" "$phase" "$vals"
    done
  done
  echo "# round,arm,full-method wall ms"
  for r in $(seq 1 "$rounds"); do
    for arm in v1 v2; do
      f="$rootalot/round$r-$arm.json"
      [ -e "$f" ] || continue
      w=$(jq -r '.rows[0].wall_seconds*1000' "$f")
      echo "round,$r,$arm,$w"
    done
  done
} >"$rootalot/evidence.csv"
echo "summary written to $rootalot/evidence.csv"
