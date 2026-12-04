#!/usr/bin/env bash
# Validation of the sieve + LA pipeline on the three curves whose class numbers PARI computes
# (gp/classgroup*.gp, GRH): P-192, P-224, P-256. Fixed polynomial counts (not time limits), so the
# relation sets are reproducible from the seed panel: seed 20261203, worker = curve * 1000 + w.
#
#   native/clgrp/validate.sh OUTDIR [NW]     (from the study directory; NW workers, default 3)
#
# Writes OUTDIR/<curve>/rel.<worker>, OUTDIR/<curve>/stats.jsonl and logs/clgrp_<curve>.json (the
# LA result, with the sha256 of every relation file appended as "relation_files").
set -euo pipefail
out=${1:?outdir}; nw=${2:-3}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
gcc -O3 -march=native -o "$out/sieve" "$here/sieve.c" -lgmp -lm
gcc -O3 -march=native -fopenmp -o "$out/la" "$here/la.c" -lgmp -lm
mkdir -p logs
#      curve  D_K                                                                                  fb      M       lp  dlp polys/worker
runs=("P-192 -24109379060336110122544161233113975664949272517896865359515                                 120000  65536  50  18  30000"
      "P-224 -9493061114565352281698673660738078664961855212656825491744070162387                          200000  65536  50  20  125000"
      "P-256 -455213823400003756884736869668539463648899917731097708475249543966132856781915               300000  131072 50  20  600000")
for r in "${runs[@]}"; do
  read -r curve D fb M lp dlp polys <<< "$r"
  num=${curve#P-}; dir="$out/$curve"; mkdir -p "$dir"; rm -f "$dir"/rel.* "$dir/stats.jsonl"
  for w in $(seq 0 $((nw - 1))); do
    W=$((num * 1000 + w))
    "$out/sieve" --D "$D" --fb "$fb" --M "$M" --lp "$lp" --dlp "$dlp" --polys "$polys" --seed 20261203 --worker "$W" \
      --out "$dir/rel.$W" --stats "$dir/stats.jsonl" > "$dir/log.$W" 2>&1 &
  done
  wait
  "$out/la" --D "$D" --fb "$fb" --target 300 --json "$dir/la.json" "$dir"/rel.* 2> "$dir/la.err"
  hashes=$(cd "$dir" && sha256sum rel.* | awk '{printf "%s[\"%s\",\"%s\"]", (NR>1?",":""), $2, $1}')
  sed "s/}\$/,\"curve\":\"$curve\",\"sieve_args\":\"--fb $fb --M $M --lp $lp --dlp $dlp --polys $polys --seed 20261203 --worker ${num}000..${num}00$((nw - 1))\",\"relation_files\":[$hashes]}/" "$dir/la.json" > "logs/clgrp_$curve.json"
  echo "$curve: $(grep -o '"h_L":[0-9]*' "logs/clgrp_$curve.json")"
done
