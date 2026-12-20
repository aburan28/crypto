#!/usr/bin/env bash
# Resume of the byte-identical rerun (DESIGN_FULL.md arm F) after the session's container was restarted at about
# 03:37 UTC on 2026-12-16 while run_full.sh was running p = 83 of the rerun. The rerun directory then held the
# controls and run_p53 .. run_p79 (all written whole, each prime's `run` writes its file only at its end) and a
# partial p = 83 log. This script does exactly what run_full.sh does for the primes that were not finished
# (83, 89, 97): same binary check, same `run` command line, same copy, then `analyze`. Nothing else changes.
# Usage: ./resume_rerun.sh   (works on results_full_rerun)
set -uo pipefail
cd "$(dirname "$0")"
OUT=results_full_rerun
REPO="${REPO:-/home/user/crypto}"
BIN="$PWD/target/release/quartic-codomain"
EXPECT_BIN=33b9a08d176e25d7a5d14b9440b98fceb28d689542a23a1bb155455b48e24fb1
got="$(sha256sum "$BIN" | cut -d' ' -f1)"
if [ "$got" != "$EXPECT_BIN" ]; then echo "binary sha256 $got != frozen $EXPECT_BIN; aborting"; exit 3; fi
{
  echo "RESUME after container restart: date_utc $(date -u +%FT%TZ); uptime: $(uptime)"
  echo "resume host: $(uname -srm); binary_sha256: $got; git_head: $(git -C "$REPO" rev-parse HEAD)"
  echo "files present at resume: $(ls $OUT/run_p*.jsonl | tr '\n' ' ')"
} >> "$OUT/provenance.txt"
cp "$OUT/pp/p83/run_stderr.log" "$OUT/pp/p83/run_stderr.interrupted.log" 2>/dev/null
for p in 83 89 97; do
  d="$OUT/pp/p$p"
  mkdir -p "$d"
  t0=$(date +%s)
  "$BIN" run --repo "$REPO" --sample "sample_full/manifest_p$p.json" --outdir "$d" --threads 4 > "$d/run.log" 2> "$d/run_stderr.log"
  rc=$?
  echo "p=$p run_exit=$rc wall_s=$(( $(date +%s) - t0 )) (after resume)" | tee -a "$OUT/wall.txt"
  if [ "$rc" -eq 0 ] && [ -f "$d/run_p$p.jsonl" ]; then cp "$d/run_p$p.jsonl" "$OUT/run_p$p.jsonl"; fi
done
"$BIN" analyze --outdir "$OUT" > "$OUT/analyze.log" 2>&1; echo "analyze_exit $?" | tee -a "$OUT/wall.txt"
echo "date_utc_end: $(date -u +%FT%TZ)" >> "$OUT/provenance.txt"
echo "finished $(date -u +%FT%TZ)" > "$OUT/DONE"
