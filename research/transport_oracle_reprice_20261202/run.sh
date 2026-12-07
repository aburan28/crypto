#!/bin/sh
# Re-price the R6.8 census (exact; deterministic; seed 7 only for isogeny checks).
# Run from this directory: sh run.sh
set -eu
O=../isogeny_fibers_20261010/round6/r6_8_transport_oracle
for S in 72 144; do
  for C in j0_p18 j0_p19 j0_p20 6r_p20; do
    python3 reprice_census.py "$O/census_${C}_s$S.json" $S > "raw/reprice_${C}_s$S.json"
    python3 lemma_check.py "$O/census_${C}_s$S.json" $S > "raw/lemma_${C}_s$S.json"
  done
done
sha256sum raw/reprice_*.json raw/lemma_*.json > raw/SHA256SUMS
python3 summarize.py > raw/summary_tables.md
