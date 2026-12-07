#!/bin/bash
# 9 ecbench sessions (single thread, L0), then replay verify and band for each. Raw sessions stay under sessions/ (gitignored).
cd "$(dirname "$0")"; mkdir -p receipts; export RAYON_NUM_THREADS=1; BIN=../ic_binary_ksum_ecbench_20261201/bin/ecbench
for b in 21 24 27; do for r in 1 2 3; do n=B$b-r$r
 [ -f sessions/$n/session.json ] || { rm -rf sessions/$n; s=$(date +%s)
  $BIN run --allow-busy --lock ./.sel.lock --spec specs/$n.json --out sessions/$n --cpus none > receipts/raw_$n.log 2>&1; echo "$n run rc=$? $(( $(date +%s)-s )) s"; }
 s=$(date +%s); $BIN verify --dir sessions/$n --replay 150 --replay-seed 20261201 --out receipts/verify_$n.json > receipts/verify_$n.log 2>&1; echo "$n verify rc=$? $(( $(date +%s)-s )) s"
 $BIN band --weights 0,0.1,1 --dir sessions/$n --json receipts/band_$n.json > receipts/band_$n.log 2>&1; echo "$n band rc=$?"
done; done; echo ALLDONE
