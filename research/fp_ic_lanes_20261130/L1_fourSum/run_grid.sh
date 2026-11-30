#!/usr/bin/env bash
# Frozen grid (L1, 2026-11-30). Seed panel 1..5 per cell; streams: 1 = planted d, 2 = baseline
# residuals, 3 = vOW tables/salt/starts (derived by splitmix inside the binary). One thread.
set -u
BIN=${BIN:-/tmp/L1/target/release/l1foursum}
OUT=$(dirname "$0")/raw/grid.jsonl
: > "$OUT"
run() { nice -n 10 "$BIN" "$@" >> "$OUT" || echo "{\"error\":\"$*\"}" >> "$OUT"; }
for s in 1 2 3 4 5; do
  for b in 20 24 28 32 36; do run base --bits $b --beta 0.2 --seed $s; run vow --bits $b --beta 0.2 --seed $s; done
  run base --bits 40 --beta 0.2 --seed $s --rel-cap 32; run vow --bits 40 --beta 0.2 --seed $s
  for b in 20 24 28 32 36; do run base --bits $b --beta 0.25 --seed $s; run vow --bits $b --beta 0.25 --seed $s; done
  for b in 18 21 24 27 30; do run base --bits $b --beta 0.3333333333 --seed $s; run vow --bits $b --beta 0.3333333333 --seed $s; done
done
echo done >&2
