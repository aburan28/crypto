#!/usr/bin/env bash
set -euo pipefail

evidence_dir="research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130"
runner="$evidence_dir/ghs-strong-rho"
expected_revision="1132a0eb649ad49894eb2390a7cfc063af84004b"
primary_arm="strong-b8-mul5-walker-table"
status_file="$evidence_dir/primary-high-top-status.tsv"

test "$(sha256sum "$runner" | awk '{print $1}')" = \
  "97f18e3588a1f4c2288b94cbf6c5d58735267d2be287032276ea688a1f41688f"
touch "$status_file"

valid_cell() {
  local output_file="$1"
  local q="$2"
  local seed="$3"
  test -s "$output_file" && jq -s -e \
    --argjson q "$q" --argjson seed "$seed" --arg revision "$expected_revision" \
    --arg arm "$primary_arm" '
      length == 5 and
      ([.[] | select(.rec == "instance" and .q == $q and .seed == $seed and
                     .source_revision == $revision)] | length) == 1 and
      ([.[] | select(.rec == "calibration" and .q == $q and .seed == $seed and
                     .triples == 600)] | length) == 1 and
      ([.[] | select(.rec == "rho" and .q == $q and .seed == $seed and
                     .arm == $arm and .ok == true and .k == .k_found)] | length) == 3
    ' "$output_file" >/dev/null
}

for q in 2097091 4194271; do
  if test "$q" -eq 2097091; then
    deadline_seconds=7200
  else
    deadline_seconds=10800
  fi
  for seed in 1 2 3; do
    output_file="$evidence_dir/q${q}_s${seed}_primary_high_top.jsonl"
    stderr_file="$evidence_dir/q${q}_s${seed}_primary_high_top.stderr"
    if valid_cell "$output_file" "$q" "$seed"; then
      printf '%s\t%s\treused\t%s\n' "$q" "$seed" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$status_file"
      continue
    fi
    started="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    if timeout --signal=TERM --kill-after=30s "${deadline_seconds}s" \
      taskset -c 2 "$runner" run "$q" "$seed" 0 3 ic-repeat "$primary_arm" \
      > "$output_file" 2> "$stderr_file"; then
      cell_status=0
    else
      cell_status=$?
    fi
    finished="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    printf '%s\t%s\t%s\t%s\t%s\n' "$q" "$seed" "$cell_status" "$started" "$finished" >> "$status_file"
    if test "$cell_status" -ne 0; then
      exit "$cell_status"
    fi
    if ! valid_cell "$output_file" "$q" "$seed"; then
      printf 'run_high_top.sh: cell validation refused q=%s seed=%s\n' "$q" "$seed" >&2
      exit 65
    fi
  done
done
