#!/usr/bin/env bash
set -euo pipefail

if test "$#" -ne 1; then
  echo "usage: resume_high_top.sh BENCHMARK_RECORD" >&2
  exit 64
fi

record="$1"
root="$(git rev-parse --show-toplevel)"
evidence_rel="research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130"
evidence="$root/$evidence_rel"
cell_runner="$evidence/run_high_top_cell.sh"

"$root/scripts/checkpoint.sh" gate

for q in 2097091 4194271; do
  for seed in 1 2 3; do
    base="$evidence/q${q}_s${seed}_primary_high_top"
    set +e
    python3 "$root/tools/benchrec.py" run "$record" -- "$cell_runner" "$q" "$seed"
    cell_status=$?
    set -e

    raw=()
    for path in \
      "$base.jsonl" \
      "$base.stderr" \
      "$base.isolation.jsonl" \
      "$base.validation.json" \
      "$base.exit-status.txt"; do
      if test -f "$path"; then
        raw+=("$path")
      fi
    done
    if test "${#raw[@]}" -gt 0; then
      python3 "$root/tools/benchrec.py" add-raw "$record" "${raw[@]}"
    fi

    set +e
    python3 "$root/tools/benchrec.py" upload "$record" --all
    upload_status=$?
    "$root/scripts/checkpoint.sh" push --force
    checkpoint_status=$?
    "$root/scripts/checkpoint.sh" gate
    gate_status=$?
    set -e

    if test "$cell_status" -ne 0; then
      echo "resume_high_top.sh: stopped after q=$q seed=$seed exit=$cell_status" >&2
      exit "$cell_status"
    fi
    if test "$upload_status" -ne 0; then
      echo "resume_high_top.sh: raw upload failed after q=$q seed=$seed" >&2
      exit "$upload_status"
    fi
    if test "$checkpoint_status" -ne 0 || test "$gate_status" -ne 0; then
      echo "resume_high_top.sh: checkpoint failed after q=$q seed=$seed" >&2
      exit 67
    fi
  done
done
