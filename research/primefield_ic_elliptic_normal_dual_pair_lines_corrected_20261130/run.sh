#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
out_dir=${1:-"$study_dir/raw"}
mkdir -p "$out_dir"

PYTHONDONTWRITEBYTECODE=1 python3 "$study_dir/corrected_pair_lines.py" --selftest \
  > "$out_dir/selftest.txt"
PYTHONDONTWRITEBYTECODE=1 python3 "$study_dir/verify_result.py" --selftest \
  >> "$out_dir/selftest.txt"
PYTHONDONTWRITEBYTECODE=1 python3 "$study_dir/corrected_pair_lines.py" \
  > "$out_dir/result_a.json"
PYTHONDONTWRITEBYTECODE=1 python3 "$study_dir/corrected_pair_lines.py" \
  > "$out_dir/result_b.json"
cmp "$out_dir/result_a.json" "$out_dir/result_b.json"
PYTHONDONTWRITEBYTECODE=1 python3 "$study_dir/verify_result.py" \
  --mutations "$out_dir/result_a.json" > "$out_dir/verification.json"
sha256sum \
  "$out_dir/result_a.json" \
  "$out_dir/result_b.json" \
  "$out_dir/verification.json" \
  > "$out_dir/SHA256SUMS"
