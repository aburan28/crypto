#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
out_dir=${1:-"$study_dir/raw"}
mkdir -p "$out_dir"

python3 -B "$study_dir/character_fourier.py" --selftest > "$out_dir/selftest.txt"
python3 -B "$study_dir/verify_result.py" --selftest >> "$out_dir/selftest.txt"
python3 -B "$study_dir/character_fourier.py" > "$out_dir/result_a.json"
python3 -B "$study_dir/character_fourier.py" > "$out_dir/result_b.json"
cmp "$out_dir/result_a.json" "$out_dir/result_b.json"
python3 -B "$study_dir/verify_result.py" --mutations "$out_dir/result_a.json" \
  > "$out_dir/verification.json"
sha256sum \
  "$out_dir/result_a.json" \
  "$out_dir/result_b.json" \
  "$out_dir/verification.json" \
  > "$out_dir/SHA256SUMS"
