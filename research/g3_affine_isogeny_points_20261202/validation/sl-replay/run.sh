#!/bin/sh
# Reproduce every output in out/ (no network, no dependencies). Usage: sh run.sh [path to the repo root]
set -e
REPO=${1:-/home/user/crypto}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE"
sha256sum -c SOURCES.sha256
cargo build --release
mkdir -p out
rm -rf out_rerun
sha256sum target/release/sl-replay > out/binary.sha256
./target/release/sl-replay selftest > out/selftest.out 2> out/selftest.err
./target/release/sl-replay run "$REPO" out > out/run.stdout 2> out/run.stderr
./target/release/sl-replay run "$REPO" out_rerun > out/rerun.stdout 2> out/rerun.stderr
# a rerun in a fresh process must be byte-identical
: > out/rerun_check.txt
for f in out/*.jsonl; do
  b=$(basename "$f")
  if cmp -s "$f" "out_rerun/$b"; then echo "identical  $(sha256sum "$f" | cut -d' ' -f1)  $b" >> out/rerun_check.txt; else echo "DIFFERENT  $b" >> out/rerun_check.txt; fi
done
for b in SUMMARY.txt HASHES.txt; do
  if cmp -s "out/$b" "out_rerun/$b"; then echo "identical  $(sha256sum "out/$b" | cut -d' ' -f1)  $b" >> out/rerun_check.txt; else echo "DIFFERENT  $b" >> out/rerun_check.txt; fi
done
cat out/rerun_check.txt
