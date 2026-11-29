#!/usr/bin/env bash
# E40 runs of PROTOCOL.md (K = 61, root bases, cofactor-7 projection), 60 min on 4 threads each.
# Wall-time fields are kept (they are the measured cost information); hit lists are in the JSON.
set -euo pipefail
cd "$(dirname "$0")"
P=../native/target/release/p25
run() { echo "+ $*" >> COMMANDS.md; "$@" > /dev/null; }
run $P yield --k 61 --base root --n 4950 --targets 100000000 --seed 11 --threads 4 --max-seconds 3600 --out e40-n4950.json
run $P yield --k 61 --base root --n 12810 --targets 100000000 --seed 12 --threads 4 --max-seconds 3600 --out e40-n12810.json
echo "e40 runs done"
