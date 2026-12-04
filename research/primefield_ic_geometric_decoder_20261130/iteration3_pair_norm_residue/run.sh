#!/usr/bin/env bash
set -euo pipefail

study_dir="$(cd "$(dirname "$0")" && pwd)"
parent_dir="$(cd "$study_dir/.." && pwd)"
evidence_dir="$study_dir/evidence"
mkdir -p "$evidence_dir" "$evidence_dir/mutations"

g++ -std=c++20 -O3 -Wall -Wextra -Werror -pedantic \
  "$study_dir/pair_norm_residue.cpp" -o "$evidence_dir/pair-norm-residue"

sha256sum "$study_dir/pair_norm_residue.cpp" "$parent_dir/cyclic_zero_test.cpp" \
  "$study_dir/analyze.py" "$study_dir/verify.py" "$study_dir/mutate.py" \
  > "$evidence_dir/source.sha256"
g++ --version > "$evidence_dir/compiler.txt"

{ time -p "$evidence_dir/pair-norm-residue"; } \
  > "$evidence_dir/raw-a.jsonl" 2> "$evidence_dir/run-a.time"
{ time -p "$evidence_dir/pair-norm-residue"; } \
  > "$evidence_dir/raw-b.jsonl" 2> "$evidence_dir/run-b.time"

sha256sum "$evidence_dir/raw-a.jsonl" "$evidence_dir/raw-b.jsonl" \
  > "$evidence_dir/raw.sha256"
cmp "$evidence_dir/raw-a.jsonl" "$evidence_dir/raw-b.jsonl"

python3 "$study_dir/analyze.py" "$evidence_dir/raw-a.jsonl" \
  "$evidence_dir/raw-b.jsonl" "$evidence_dir/summary.json" \
  > "$evidence_dir/analysis.txt"
python3 "$study_dir/verify.py" "$evidence_dir/raw-a.jsonl" \
  "$evidence_dir/raw-b.jsonl" "$evidence_dir/summary.json" \
  > "$evidence_dir/verifier.json"

for mode in field size curve seed row_count decision; do
  mutation_dir="$evidence_dir/mutations/$mode"
  mkdir -p "$mutation_dir"
  python3 "$study_dir/mutate.py" "$mode" \
    "$evidence_dir/raw-a.jsonl" "$evidence_dir/raw-b.jsonl" \
    "$evidence_dir/summary.json" "$mutation_dir/raw-a.jsonl" "$mutation_dir/raw-b.jsonl"
  set +e
  python3 "$study_dir/verify.py" "$mutation_dir/raw-a.jsonl" \
    "$mutation_dir/raw-b.jsonl" "$mutation_dir/raw-a.jsonl.summary" \
    > "$mutation_dir/verifier.stdout" 2> "$mutation_dir/verifier.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$mutation_dir/exit-code.txt"
  if [[ "$status" -eq 0 ]]; then
    printf 'negative control was accepted: %s\n' "$mode" >&2
    exit 1
  fi
done

sha256sum "$evidence_dir/summary.json" "$evidence_dir/verifier.json" \
  "$evidence_dir"/mutations/*/exit-code.txt > "$evidence_dir/derived.sha256"
