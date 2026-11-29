#!/usr/bin/env bash
# AMENDMENT3.md: confirmatory root-versus-random test (K = 31, fresh streams) and E40 planted controls.
set -euo pipefail
cd "$(dirname "$0")"
P=../native/target/release/p25
run() { echo "+ $*" >> COMMANDS.md; "$@" > /dev/null; }
echo '# AMENDMENT3: confirmatory root-vs-random and E40 planted controls' >> COMMANDS.md
mkdir -p confirm
for cell in "231 100000" "462 20000"; do
  set -- $cell
  n=$1; T=$2
  run $P yield --k 31 --base root --n $n --targets $T --seed 21 --no-project --threads 4 --deterministic --out confirm/k31-n$n-root.json
  B=$(python3 -c "import json;print(json.load(open('confirm/k31-n$n-root.json'))['B'])")
  for s in $(seq 201 216); do
    run $P yield --k 31 --base random --b $B --targets $T --seed 21 --base-seed $s --no-project --threads 4 --deterministic --out confirm/k31-n$n-random$s.json
  done
done
run $P planted --k 61 --base root --n 4950 --count 16 --seed 3 --deterministic --out e40-planted-n4950.json
run $P planted --k 61 --base root --n 12810 --count 16 --seed 3 --deterministic --out e40-planted-n12810.json
echo "confirm done"
