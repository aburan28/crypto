#!/usr/bin/env bash
set -uo pipefail

here=$(cd -- "$(dirname -- "$0")" && pwd)
root=$(cd -- "$here/../.." && pwd)
out=${1:-"$here/raw"}
mkdir -p "$out/a" "$out/b"

run_one() {
  local repeat=$1
  local kind=$2
  local p=$3
  local n=$4
  local arm=$5
  local stem="$out/$repeat/$kind-p$p-n$n-$arm"
  local script
  if [[ "$kind" == quotient ]]; then
    script="$here/rankdrop_quotient.py"
  else
    script="$here/remainder_cell.py"
  fi
  (
    ulimit -v 4194304
    timeout --signal=TERM --kill-after=30s 900s \
      python3 -B "$script" --p "$p" --n "$n" --arm "$arm"
  ) >"$stem.json.tmp" 2>"$stem.stderr"
  local status=$?
  printf '%s\n' "$status" >"$stem.exit"
  if [[ $status -eq 0 ]]; then
    mv "$stem.json.tmp" "$stem.json"
  else
    mv "$stem.json.tmp" "$stem.partial"
  fi
}

python3 -B "$here/rankdrop_quotient.py" --selftest >"$out/producer-selftest.txt"
python3 -B "$here/verify_result.py" --selftest >"$out/verifier-selftest.txt"

for repeat in a b; do
  for p in 31 61 101; do
    for n in 5 10; do
      for arm in fresh planted; do
        run_one "$repeat" quotient "$p" "$n" "$arm"
        run_one "$repeat" remainder "$p" "$n" "$arm"
      done
    done
  done
  python3 -B "$here/aggregate.py" "$out/$repeat" >"$out/result_$repeat.json"
done

cmp "$out/result_a.json" "$out/result_b.json"
python3 -B "$here/verify_panel.py" "$out/result_a.json" --mutations >"$out/verification.json"
sha256sum "$out/result_a.json" "$out/result_b.json" "$out/verification.json" \
  "$out/producer-selftest.txt" "$out/verifier-selftest.txt" >"$out/SHA256SUMS"
