#!/usr/bin/env bash
# From the study folder. EXPORT_DIR retains the combined point data.
set -euo pipefail
export LC_ALL=C
export RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
out=${EXPORT_DIR:-$work/result}
mkdir -p "$out/base"
out=$(cd "$out" && pwd)
crate=../smoothness_fp_20261205/native/surface-sections
old=../smoothness_k3_fibres_20261211
sha256sum --quiet -c SHA256SUMS
(cd "$old" && EXPORT_DIR="$out/base" bash replay.sh)
cargo build --manifest-path "$crate/Cargo.toml" --target-dir "$work/build" --release
"$work/build/release/surface-sections" --k3-panel uncapped ../smoothness_k3_panel_20261211/traces "$out/base" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
for f in records/*; do cmp "$f" "$out/${f##*/}"; done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
rustc -O --edition=2021 "$old/read.rs" -o "$out/read-base"
bash fibre.sh "$out" 4 710 | grep -Fx $'208\t3519\t44\t5\t5\t-6,-3,-3,3,6,0,-3,3,-2,0'
bash fibre.sh "$out" 7 1419 | grep -Fx $'2826\t2738\t22\t5\t-1\t-1,2,-1,-4,-1,-4,5,5,-1,1'
bash fibre.sh "$out" 4 39 | awk '$3=="outside"{n++}END{exit n!=4077}'
echo "Matched all uncapped distributions, extrema, labels, witnesses and reader controls."
