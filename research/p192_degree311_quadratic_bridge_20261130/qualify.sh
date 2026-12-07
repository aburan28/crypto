#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_quadratic_bridge_20261130
run=${1:-$study/runs/local-20261130-a}
out=${2:-$study/qualification/local-20261130-a}
test ! -e "$out"
mkdir -p "$out"
bash "$study/build.sh" "$study/build/diagnostic" -O2 > "$out/build.stdout" 2> "$out/build.stderr"
g++ -O2 -std=c++20 -Wall -Wextra -Wpedantic -I"${JSON_INCLUDE:-/workspace/.p192-replay-deps}" "$study/check_results.cpp" -o "$study/build/check_results" > "$out/checker-build.stdout" 2> "$out/checker-build.stderr"
for mode in toy p192; do
  (ulimit -v 2097152; timeout --signal=TERM --kill-after=5s 120s taskset -c 0 "$study/build/diagnostic" "--$mode" "$out/$mode.json") > "$out/$mode.stdout" 2> "$out/$mode.stderr"
  "$study/build/check_results" --compare "$run/$mode.json" "$out/$mode.json" > "$out/$mode.compare.stdout" 2> "$out/$mode.compare.stderr"
done
for mutation in changed-y changed-cost false-check remove-point; do
  "$study/build/check_results" --mutate "$run/toy.json" "$out/$mutation.json" "$mutation"
  set +e
  "$study/build/check_results" --compare "$out/$mutation.json" "$out/toy.json" > "$out/$mutation.stdout" 2> "$out/$mutation.stderr"
  rc=$?
  set -e
  printf '%s\n' "$rc" > "$out/$mutation.exit"
  test "$rc" -eq 1
done
sha256sum -c "$study/FROZEN_INPUTS.sha256" > "$out/frozen-input-check.txt"
find "$out" -maxdepth 1 -type f ! -name output-sha256.txt -print0 | sort -z | xargs -0 sha256sum > "$out/output-sha256.txt"
