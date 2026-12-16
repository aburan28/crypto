#!/usr/bin/env bash
# Check fixed, public toy fixtures and integer accounting. No P-61 table.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

# Use the archived files or the commit objects in a sparse Git checkout.
inputs=../kaarelson_mirror_20261210
for file in lookcnt_exec.rs cccmd_exec.rs engine_count.rs; do
  if [[ -r "$inputs/$file" ]]; then
    cp "$inputs/$file" "$work/$file"
  else
    git show "HEAD:research/kaarelson_mirror_20261210/$file" > "$work/$file"
  fi
done
cp ../p61_interval_m7_20261215/ledger.csv "$work/ledger.csv"
(
  cd "$work"
  sha256sum -c - <<'HASHES'
2dea92955df538cb3d04501c31de233f3d8f701255c2b5c0ca3627a4e4b353ff  lookcnt_exec.rs
1f534c481054607be3eaae6ba3995ead573c4ada46982202a84376a438854cb4  cccmd_exec.rs
45b4edc6baaccfb77e762891228bc50788435dd29d6f8a3db6f3a6aba783f47d  engine_count.rs
8248ba6fd085fc8648fd171c216c177850b37929a0d3f92a2766e9b7fd544ff9  ledger.csv
HASHES
  awk -F, '
    $1=="fixed_prefix_counts_lower_first_block" && $3==1356322 {a=1}
    $1=="expected_prefix_counts_lower_retries" && $3==689028 {b=1}
    $1=="expected_prefix_counts_upper_retries" && $4==82190812 {c=1}
    END {exit !(a && b && c)}
  ' ledger.csv
)
export LOOK_SOURCE="$work/lookcnt_exec.rs" CC_SOURCE="$work/cccmd_exec.rs"
for mode in optimized checked; do
  cpp=(-std=c++20 -O2 -Wall -Wextra -Werror)
  rs=(--edition 2021 -D warnings -C overflow-checks=yes)
  if [[ $mode == checked ]]; then
    cpp+=(-fsanitize=undefined -fno-sanitize-recover=all)
  else
    rs+=(-O)
  fi
  g++ "${cpp[@]}" dispatch_cost.cpp -lgmpxx -lgmp -o "$work/dispatch"
  rustc "${rs[@]}" prefix_check.rs -o "$work/prefix"
  for exe in dispatch prefix; do
    (ulimit -v 1048576; timeout 90 "$work/$exe") > "$work/$exe.csv"
    cmp "$exe.csv" "$work/$exe.csv"
    echo "$mode $exe matched"
  done
done
