#!/usr/bin/env bash
set -euo pipefail

root_dir="$(cd "$(dirname "$0")/../.." && pwd)"
study_dir="$root_dir/research/primefield_ic_geometric_decoder_20261130"
evidence_dir="$study_dir/evidence"
mkdir -p "$evidence_dir"

g++ -std=c++20 -O3 -Wall -Wextra -Werror -pedantic \
  "$study_dir/cyclic_zero_test.cpp" -o "$evidence_dir/cyclic-zero-test"

sha256sum "$study_dir/cyclic_zero_test.cpp" > "$evidence_dir/source.sha256"
g++ --version > "$evidence_dir/compiler.txt"

/usr/bin/time -v "$evidence_dir/cyclic-zero-test" \
  > "$evidence_dir/raw-a.jsonl" 2> "$evidence_dir/run-a.time"
/usr/bin/time -v "$evidence_dir/cyclic-zero-test" \
  > "$evidence_dir/raw-b.jsonl" 2> "$evidence_dir/run-b.time"

sha256sum "$evidence_dir/raw-a.jsonl" "$evidence_dir/raw-b.jsonl" \
  > "$evidence_dir/raw.sha256"
cmp "$evidence_dir/raw-a.jsonl" "$evidence_dir/raw-b.jsonl"

python3 "$study_dir/analyze.py" "$evidence_dir/raw-a.jsonl" \
  "$evidence_dir/summary.json" > "$evidence_dir/analysis.txt"
python3 "$study_dir/verify.py" "$evidence_dir/raw-a.jsonl" \
  "$evidence_dir/summary.json" > "$evidence_dir/verifier.json"

sha256sum "$evidence_dir/summary.json" "$evidence_dir/verifier.json" \
  > "$evidence_dir/derived.sha256"
