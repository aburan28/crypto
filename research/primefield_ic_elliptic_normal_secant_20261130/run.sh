#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
out_dir=${1:-"$study_dir/raw"}
mkdir -p "$out_dir"

g++ -std=c++20 -O3 -Wall -Wextra -Werror -pedantic \
  "$study_dir/section_locator.cpp" -o "$out_dir/section_locator"
"$out_dir/section_locator" --selftest > "$out_dir/selftest.txt"
/usr/bin/time -f '%e' -o "$out_dir/wall_a_seconds.txt" \
  "$out_dir/section_locator" > "$out_dir/result_a.json"
/usr/bin/time -f '%e' -o "$out_dir/wall_b_seconds.txt" \
  "$out_dir/section_locator" > "$out_dir/result_b.json"
cmp "$out_dir/result_a.json" "$out_dir/result_b.json"
python3 "$study_dir/verify.py" --mutations "$out_dir/result_a.json" \
  > "$out_dir/verification.json"
sha256sum "$out_dir/result_a.json" "$out_dir/result_b.json" \
  "$out_dir/verification.json" > "$out_dir/SHA256SUMS"
