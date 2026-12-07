#!/usr/bin/env bash
# PDP-gate 2 phase 2 driver (PROTOCOL.md, frozen 2026-12-04). Scheduling only:
# every number comes from the native binary (one complete f4_tower call per
# chart and target, plus its quotient dimension D_quot and exported leading
# monomials for the independent P5 recount). Two fixed slots, each pinned to
# one CPU, each running its ladders in order; per process 7 GiB address space
# and 3600 s wall; whole run at most 10 h.
#
#   run.sh <pdp_union_extract binary> <run dir>
set -euo pipefail

if [[ "${1:-}" == "--ladder" ]]; then
  shift
  B=$1 OUT=$2 CPU=$3 DEADLINE=$4 P=$5 M=$6 CH=$7 TMIN=$8 TMAX=$9
  stopped=""
  for ((t = TMIN; t <= TMAX; t++)); do
    mapfile -t labels < <("$B" plan "$P" "$M" "$t" 2>/dev/null)
    for l in "${labels[@]}"; do
      f="$OUT/cases/p${P}_m${M}_${CH}_t${t}_${l}.json"
      started=$(date -u +%Y-%m-%dT%H:%M:%SZ)
      if [[ -n "$stopped" ]]; then
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$P" "$M" "$CH" "$t" "$l" "$stopped" "-" "0" "$started" >>"$OUT/manifest.$CPU.tsv"
        continue
      fi
      if (($(date +%s) >= DEADLINE)); then
        stopped="not_run_deadline"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$P" "$M" "$CH" "$t" "$l" "$stopped" "-" "0" "$started" >>"$OUT/manifest.$CPU.tsv"
        continue
      fi
      s=$(date +%s.%N)
      set +e
      timeout -s KILL 3600 prlimit --as=7516192768 taskset -c "$CPU" \
        "$B" case "$P" "$M" "$CH" "$t" "$l" "$f" >"$OUT/stdout.$CPU.tmp" 2>>"$OUT/stderr.$CPU.log"
      code=$?
      set -e
      cat "$OUT/stdout.$CPU.tmp" >>"$OUT/stdout.$CPU.log"
      line=$(tail -n 1 "$OUT/stdout.$CPU.tmp")
      wall=$(echo "$(date +%s.%N) - $s" | bc)
      status=${line#status }
      case "$code" in
        0) ;;
        137) status="killed_time" ;;
        134) status="killed_memory" ;;
        *) [[ "$status" == "complete" || "$status" == "stopped" ]] || status="error_exit_$code" ;;
      esac
      [[ -n "$status" ]] || status="error_exit_$code"
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$P" "$M" "$CH" "$t" "$l" "$status" "$code" "$wall" "$started" >>"$OUT/manifest.$CPU.tsv"
      if [[ "$status" != "complete" ]]; then
        stopped="stopped_by_rule"
      fi
    done
  done
  exit 0
fi

B=$(realpath "$1")
OUT=$2
mkdir -p "$OUT/cases"
OUT=$(realpath "$OUT")
DEADLINE=$(($(date +%s) + 36000))
{
  echo "# pdp-union-extract run, PROTOCOL.md frozen 2026-12-04 (phase 2)"
  echo "# started_utc $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "# commit $(git rev-parse HEAD)"
  echo "# source_dirty $(git status --porcelain -- src Cargo.toml research/pdp_charted_union_extract_20261204/union_extract.rs research/pdp_charted_union_extract_20261204/union_check.rs research/pdp_charted_union_extract_20261204/run.sh | wc -l)"
  echo "# binary_sha256 $(sha256sum "$B" | cut -d' ' -f1)"
  echo "# rustc $(rustc --version)"
  echo "# kernel $(uname -r) nproc $(nproc) mem_kib $(grep MemTotal /proc/meminfo | awk '{print $2}')"
  echo "# bounds max_degree 32 max_nnz 4e8 max_dense 8e8 deadline none; process as 7 GiB wall 3600 s; B_dim 2^20; run 10 h"
} >"$OUT/manifest.header"

# Static, deterministic slot assignment (the two heavy m = 4 G ladders apart).
slot_a=(
  "769 4 G 2 5" "12289 3 G 2 7" "12289 2 G 2 10" "769 4 C 2 5" "769 4 I 2 5"
  "769 3 C 2 7" "769 3 I 2 7" "12289 2 C 2 10"
)
slot_b=(
  "12289 4 G 2 5" "769 3 G 2 7" "12289 4 C 2 5" "12289 4 I 2 5"
  "12289 3 C 2 7" "12289 3 I 2 7"
)
run_slot() {
  local cpu=$1
  shift
  for lad in "$@"; do
    # shellcheck disable=SC2086
    "$0" --ladder "$B" "$OUT" "$cpu" "$DEADLINE" $lad
  done
}
run_slot 1 "${slot_a[@]}" &
pa=$!
run_slot 2 "${slot_b[@]}" &
pb=$!
wait "$pa" "$pb"

cat "$OUT"/manifest.1.tsv "$OUT"/manifest.2.tsv | sort -t$'\t' -k1,1n -k2,2n -k3,3 -k4,4n >"$OUT/manifest.tsv"
(cd "$OUT/cases" && sha256sum -- *.json >../SHA256SUMS)
echo "# finished_utc $(date -u +%Y-%m-%dT%H:%M:%SZ)" >>"$OUT/manifest.header"
