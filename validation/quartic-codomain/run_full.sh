#!/usr/bin/env bash
# Full-census run of the quartic codomain check (DESIGN_FULL.md). Codomain order only.
# Usage: ./run_full.sh OUTDIR [primary|rerun]
#   primary: controls, ten per-prime runs, Rust analyze, independent Python checker per prime (check.py, unchanged).
#   rerun:   the same controls and runs into a second directory for the byte-identical comparison (no checker).
# The binary is the one frozen in DESIGN_FULL.md section 3; the script aborts if its sha256 differs.
set -uo pipefail
cd "$(dirname "$0")"
CRATE="$PWD"
OUT="${1:?usage: run_full.sh OUTDIR [primary|rerun]}"
MODE="${2:-primary}"
REPO="${REPO:-/home/user/crypto}"
BIN="$CRATE/target/release/quartic-codomain"
EXPECT_BIN=33b9a08d176e25d7a5d14b9440b98fceb28d689542a23a1bb155455b48e24fb1
CEN="$REPO/research/g3_affine_isogeny_points_20261202/data/census_main.jsonl"
PRIMES="53 59 61 67 71 73 79 83 89 97"
got="$(sha256sum "$BIN" | cut -d' ' -f1)"
if [ "$got" != "$EXPECT_BIN" ]; then echo "binary sha256 $got != frozen $EXPECT_BIN; aborting"; exit 3; fi
DIRTY="$(git -C "$REPO" status --porcelain -- validation/quartic-codomain | wc -l)"   # before any output file exists
mkdir -p "$OUT/pp"
{
  echo "mode: $MODE"
  echo "date_utc_start: $(date -u +%FT%TZ)"
  echo "host: $(uname -srm)"
  echo "nproc: $(nproc)"
  echo "rustc: $(rustc --version)"
  echo "cargo: $(cargo --version)"
  echo "python: $(python3 -I -c 'import sys, numpy; print(sys.version.split()[0], "numpy", numpy.__version__)')"
  echo "binary_sha256: $got"
  echo "git_head: $(git -C "$REPO" rev-parse HEAD)"
  echo "git_branch: $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
  echo "git_status_crate_porcelain_lines: $DIRTY"
  echo "check_py_sha256: $(sha256sum check.py | cut -d' ' -f1)"
  echo "extra_py_sha256: $(sha256sum extra.py | cut -d' ' -f1)"
  echo "manifests:"
  sha256sum sample_full/manifest_p*.json sample_full/degenerate.json
  echo "inputs:"
  "$BIN" inputs --repo "$REPO"
} > "$OUT/provenance.txt"
"$BIN" selftest --repo "$REPO" 2>/dev/null | tee "$OUT/selftest.txt" | tail -2
"$BIN" ka47 --repo "$REPO" --outdir "$OUT" | tee "$OUT/ka47.txt"
"$BIN" kacount --repo "$REPO" --outdir "$OUT" > "$OUT/kacount.log"; cat "$OUT/kacount.txt" | tail -1
: > "$OUT/wall.txt"
for p in $PRIMES; do
  d="$OUT/pp/p$p"
  mkdir -p "$d"
  t0=$(date +%s)
  "$BIN" run --repo "$REPO" --sample "sample_full/manifest_p$p.json" --outdir "$d" --threads 4 > "$d/run.log" 2> "$d/run_stderr.log"
  rc=$?
  echo "p=$p run_exit=$rc wall_s=$(( $(date +%s) - t0 ))" | tee -a "$OUT/wall.txt"
  if [ "$rc" -eq 0 ] && [ -f "$d/run_p$p.jsonl" ]; then cp "$d/run_p$p.jsonl" "$OUT/run_p$p.jsonl"; fi
  if [ "$MODE" = primary ]; then
    ( nice -n 19 python3 -I check.py "$d" "$CEN" --n2-every 1 > "$d/check_py.txt" 2>&1; echo "check_py_exit $?" >> "$d/check_py.txt" ) &
  fi
done
"$BIN" analyze --outdir "$OUT" > "$OUT/analyze.log" 2>&1; echo "analyze_exit $?" | tee -a "$OUT/wall.txt"
wait
echo "date_utc_end: $(date -u +%FT%TZ)" >> "$OUT/provenance.txt"
echo "finished $(date -u +%FT%TZ)" > "$OUT/DONE"
