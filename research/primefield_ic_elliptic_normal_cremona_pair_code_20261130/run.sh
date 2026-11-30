#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "$0")/../.." && pwd)"
experiment="$repo_root/research/primefield_ic_elliptic_normal_cremona_pair_code_20261130"
output_dir="${1:-$experiment/raw}"
mkdir -p "$output_dir"

python3 -B "$experiment/cremona_pair_code.py" --selftest >"$output_dir/selftest.txt"
python3 -B "$experiment/verify_result.py" --selftest >>"$output_dir/selftest.txt"
python3 -B "$experiment/cremona_pair_code.py" >"$output_dir/result_a.json"
python3 -B "$experiment/cremona_pair_code.py" >"$output_dir/result_b.json"
cmp "$output_dir/result_a.json" "$output_dir/result_b.json"
python3 -B "$experiment/verify_result.py" --mutations "$output_dir/result_a.json" >"$output_dir/verification.json"

cd "$repo_root"
sha256sum \
  research/primefield_ic_elliptic_normal_cremona_pair_code_20261130/raw/result_a.json \
  research/primefield_ic_elliptic_normal_cremona_pair_code_20261130/raw/result_b.json \
  research/primefield_ic_elliptic_normal_cremona_pair_code_20261130/raw/verification.json \
  research/primefield_ic_elliptic_normal_cremona_pair_code_20261130/raw/selftest.txt \
  >"$output_dir/SHA256SUMS"
