#!/bin/sh
# Reproduce every output in out/ (no network, no dependencies). Usage: sh run.sh <path to the study dir>
set -e
STUDY=${1:-/home/user/crypto/research/g3_affine_isogeny_points_20261202}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE"
sha256sum -c SOURCES.sha256
cargo build --release
mkdir -p out
sha256sum target/release/census-replay > out/binary.sha256
./target/release/census-replay check "$STUDY" out > out/check.out
./target/release/census-replay null  "$STUDY" out > out/null.out
sha256sum "$STUDY/data/census_main.jsonl" "$STUDY/data/census_aa.jsonl" > out/input_hashes.txt
