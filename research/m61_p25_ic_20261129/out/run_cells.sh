#!/usr/bin/env bash
# Toy cells of PROTOCOL.md as amended by AMENDMENT1.md. Deterministic; wall-time fields nulled.
set -euo pipefail
cd "$(dirname "$0")"
P=../native/target/release/p25
D="--deterministic"
run() { echo "+ $*" >> COMMANDS.md; "$@" > /dev/null; }
: > COMMANDS.md
echo '# Commands that produced the files in this directory (run from out/)' >> COMMANDS.md

$P info --k 17 > info-k17.json; $P info --k 19 > info-k19.json; $P info --k 31 > info-k31.json; $P info --k 61 > info-k61.json
echo '+ p25 info --k {17,19,31,61} > info-k*.json' >> COMMANDS.md
run $P gate --out gate.json

# ---- K = 17: root(102); projected (r = 3541) and unprojected; controls
for proj in "" "--no-project"; do
  tag=proj; [ -n "$proj" ] && tag=full
  run $P yield --k 17 --base root --n 102 --targets 400 --seed 1 $proj $D --out k17-n102-root-$tag.json
  for s in 101 102 103 104 105; do
    run $P yield --k 17 --base random --b "$(python3 -c "import json;print(json.load(open('k17-n102-root-$tag.json'))['B'])")" --targets 400 --seed 1 --base-seed $s $proj $D --out k17-n102-random$s-$tag.json
  done
  run $P yield --k 17 --base ap --b "$(python3 -c "import json;print(json.load(open('k17-n102-root-$tag.json'))['B'])")" --targets 400 --seed 1 --base-seed 101 $proj $D --out k17-n102-ap-$tag.json
  run $P planted --k 17 --base root --n 102 --count 16 --seed 3 $proj $D --out k17-n102-planted-$tag.json
done
run $P solve --k 17 --base root --n 102 --seed 5 --extra 16 $D --out k17-n102-solve.json

# ---- K = 19 and K = 31: unprojected yield cells, projected solves
cell() { # K n T
  local K=$1 n=$2 T=$3 B
  run $P yield --k $K --base root --n $n --targets $T --seed 1 --no-project $D --out k$K-n$n-root-full.json
  B=$(python3 -c "import json;print(json.load(open('k$K-n$n-root-full.json'))['B'])")
  for s in 101 102 103 104 105; do
    run $P yield --k $K --base random --b $B --targets $T --seed 1 --base-seed $s --no-project $D --out k$K-n$n-random$s-full.json
  done
  run $P yield --k $K --base ap --b $B --targets $T --seed 1 --base-seed 101 --no-project $D --out k$K-n$n-ap-full.json
  run $P planted --k $K --base root --n $n --count 16 --seed 3 --no-project $D --out k$K-n$n-planted-full.json
  run $P solve --k $K --base root --n $n --seed 5 --extra 16 $D --out k$K-n$n-solve.json
}
cell 19 171 400
cell 19 342 400
cell 31 231 20000
cell 31 462 4000
cell 31 1023 400
echo "toy cells done"
