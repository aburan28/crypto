#!/usr/bin/env bash
# AMENDMENT2.md: one-relation-per-target rank and solves on every K <= 31 cell.
set -euo pipefail
cd "$(dirname "$0")"
P=../native/target/release/p25
run() { echo "+ $*" >> COMMANDS.md; "$@" > /dev/null; }
echo '# AMENDMENT2: one relation per target' >> COMMANDS.md
for cell in "17 102" "19 171" "19 342" "31 231" "31 462" "31 1023"; do
  set -- $cell
  run $P solve --k $1 --base root --n $2 --seed 5 --extra 16 --one-per-target --deterministic --out k$1-n$2-solve1-proj.json
  run $P solve --k $1 --base root --n $2 --seed 5 --extra 16 --one-per-target --no-project --deterministic --out k$1-n$2-solve1-full.json
done
echo "one-per-target done"
