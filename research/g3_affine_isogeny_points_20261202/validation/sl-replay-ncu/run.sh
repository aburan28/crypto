#!/bin/sh
# Reproduce validation/sl-replay/out_ncu/ (no network, no dependencies). Usage: sh run.sh [path to the repo root]
# Needs validation/sl-replay/out/*.jsonl (regenerate with validation/sl-replay/run.sh if absent; hashes are pinned in the binary).
set -e
REPO=${1:-/home/user/crypto}
HERE=$(cd "$(dirname "$0")" && pwd)
SL=$REPO/research/g3_affine_isogeny_points_20261202/validation/sl-replay/out
OUT=$REPO/research/g3_affine_isogeny_points_20261202/validation/sl-replay/out_ncu
cd "$HERE"
sha256sum -c SOURCES.sha256
cargo build --release
mkdir -p "$OUT"
sha256sum target/release/sl-replay-ncu > "$OUT/binary.sha256"
./target/release/sl-replay-ncu scan "$REPO" "$OUT" 20261272 > "$OUT/scan_20261272.stdout" 2> "$OUT/scan_20261272.stderr"
./target/release/sl-replay-ncu scan "$REPO" "$OUT" 20261273 > "$OUT/scan_20261273.stdout" 2> "$OUT/scan_20261273.stderr"
./target/release/sl-replay-ncu analyze "$REPO" "$SL" "$OUT" "$OUT/scan_seed20261272.jsonl" "$OUT/scan_seed20261273.jsonl" > "$OUT/analyze.stdout"
./target/release/sl-replay-ncu null "$REPO" "$SL" "$OUT" 1000000 > "$OUT/null.stdout"
python3 -I ncu_crosscheck.py "$REPO" "$SL" "$OUT/scan_seed20261272.jsonl" > "$OUT/crosscheck.out"
python3 -I formula_degrees.py "$REPO" > "$OUT/formula_degrees.out"
