#!/bin/bash
# Restore existing independent oracle bytes; do not recompute curve data.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-runtime-20261129
original=research/prime_conductor_gap80_20261031/twist-transport-20261119
archive="$original/raw-results.tar.xz"
expected=e33b1259ac0710fb7a1b8a87bb5091a5c0b8477356276cbd489b485430eec259
printf '%s  %s\n' "$expected" "$archive" | sha256sum -c -
scratch=/workspace/recovery-tools/qualification-cwd
test ! -e "$scratch" || { echo 'fresh oracle scratch required' >&2; exit 2; }
destination="$scratch/$original"
mkdir -p "$destination/inputs" "$destination/qualification-a"
for name in p71-d1 p71-d2 p71-d3 p71-d4 p71-d5 p71-d7 p11-d1 p11-d2 p11-d4; do
  cp "$original/inputs/$name.txt" "$destination/inputs/$name.txt"
  # stdout extraction never follows an archive path onto the host filesystem.
  tar -xJOf "$archive" "qualification-a/$name-prepared.stdout" > "$destination/qualification-a/$name-prepared.stdout"
done
sha256sum "$archive" "$destination/inputs/"* "$destination/qualification-a/"* > "$study/reference-fixtures.sha256"
