#!/usr/bin/env bash
# Run in the study directory. Set EXPORT_DIR to retain point records.
set -euo pipefail
export LC_ALL=C
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
out=${EXPORT_DIR:-$work/census}
mkdir -p "$out"
crate=../smoothness_fp_20261205/native/surface-sections
rows=../smoothness_k3_panel_20261211/traces
sha256sum --quiet -c SHA256SUMS
(cd "$rows/.." && sha256sum --quiet -c SHA256SUMS)
(cd ../smoothness_k3_covering_20261211 && sha256sum --quiet -c SHA256SUMS)
cargo test --release --manifest-path "$crate/Cargo.toml" --target-dir "$work/build"
cargo build --release --manifest-path "$crate/Cargo.toml" --target-dir "$work/build"
exe="$work/build/release/surface-sections"
mkdir "$work/control"
"$exe" --k3-panel cover "$rows" "$work/control" > "$work/cover.txt"
cmp "$work/cover.txt" ../smoothness_k3_covering_20261211/run.txt
(cd "$work/control" && sha256sum --quiet -c "$here"/../smoothness_k3_covering_20261211/EXPORTS.sha256)
"$exe" --k3-panel fibres "$rows" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
for f in records/*; do cmp "$f" "$out/${f##*/}"; done
(cd "$out" && sha256sum --quiet -c "$here/EXPORTS.sha256")
rustc --edition=2021 -O read.rs -o "$work/read"
for i in {1..8}; do
    tail -n +2 "$work/control/points-$i.tsv" | cut -f1,2,3,5,7 | cmp - "$out/zero-$i.tsv"
    "$work/read" "$out" "$i" 0 | tail -n +2 | cut -f1-5 | cmp - "$out/zero-$i.tsv"
done
"$work/read" "$out" 2 1 | grep -Fx $'124\t988\t12\t4\t-1\t6369\t0\t2,-4,2,-1,-1,2,-4,-1,1,1'
echo "Matched the eight zero controls, full census, signed words and polynomial witnesses."
