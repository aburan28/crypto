#!/usr/bin/env bash
set -euo pipefail
cd /home/user/crypto/validation/quartic-codomain
REPO=/home/user/crypto
BIN=$PWD/target/release/quartic-codomain
rm -rf results_rerun; mkdir -p results_rerun
"$BIN" ka47 --repo "$REPO" --outdir results_rerun > /dev/null
"$BIN" kacount --repo "$REPO" --outdir results_rerun > /dev/null
"$BIN" run --repo "$REPO" --sample sample_manifest.json --outdir results_rerun 2>/dev/null > /dev/null
"$BIN" analyze --outdir results_rerun > /dev/null
for f in run_p53.jsonl run_p59.jsonl run_p61.jsonl run_p67.jsonl run_p71.jsonl run_p73.jsonl run_p79.jsonl run_p83.jsonl run_p89.jsonl run_p97.jsonl ka47_builder.jsonl kacount.txt summary.txt; do
  a=$(sha256sum "results/$f" | cut -d' ' -f1); c=$(sha256sum "results_rerun/$f" | cut -d' ' -f1)
  if [ "$a" = "$c" ]; then echo "IDENTICAL $f $a"; else echo "DIFFERENT $f $a $c"; fi
done | tee results/rerun_compare.txt
echo "rerun finished $(date -u +%FT%TZ)" >> results/rerun_compare.txt
