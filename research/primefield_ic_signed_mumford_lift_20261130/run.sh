#!/usr/bin/env bash
set -uo pipefail

here=$(cd -- "$(dirname -- "$0")" && pwd)
out=${1:-"$here/raw"}
mkdir -p "$out/a" "$out/b"

python3 -B "$here/signed_mumford.py" --selftest >"$out/producer-selftest.txt"
python3 -B "$here/verify_arm.py" --selftest >"$out/verifier-selftest.txt"

for repeat in a b; do
  for p in 31 61 101; do
    for n in 5 10; do
      for arm in fresh planted; do
        for chart in main boundary; do
          for kind in candidate random; do
            "$here/run_arm.sh" "$out/$repeat" "$p" "$n" "$arm" "$chart" "$kind" || true
          done
        done
      done
    done
  done
  python3 -B "$here/aggregate.py" "$out/$repeat" >"$out/result_$repeat.json"
done

cmp "$out/result_a.json" "$out/result_b.json"
python3 -B "$here/verify_panel.py" "$out/result_a.json" --mutations >"$out/verification.json"
sha256sum "$out/result_a.json" "$out/result_b.json" "$out/verification.json" \
  "$out/producer-selftest.txt" "$out/verifier-selftest.txt" >"$out/SHA256SUMS"
