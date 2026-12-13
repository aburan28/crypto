#!/usr/bin/env bash
# Run in this study directory. --finite checks the combinatorial certificate alone.
set -euo pipefail
export LC_ALL=C
export RUSTFLAGS="-C overflow-checks=yes"
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
for tool in verify read; do
    rustc --edition 2021 -O -C overflow-checks=yes --test "$tool.rs" -o "$work/$tool-test"
    "$work/$tool-test"
done
rustc --edition 2021 -O -C overflow-checks=yes verify.rs -o "$work/verify"
"$work/verify" > "$work/checks.txt"
cmp checks.txt "$work/checks.txt"
echo 'Matched the finite lower bounds, constructions and lookup records.'
if [[ ${1:-} == --finite ]]; then exit 0; fi
out=${EXPORT_DIR:-$work/outputs}
mkdir -p "$out/uncapped"
out=$(cd "$out" && pwd)
(crate=../smoothness_k3_uncapped_20261211; cd "$crate" && EXPORT_DIR="$out/uncapped" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --target-dir "$work/build" --release
"$work/build/release/surface-sections" --k3-panel dictionary ../smoothness_k3_panel_20261211/traces "$out/uncapped" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
for f in records/*; do cmp "$f" "$out/${f##*/}"; done
(cd "$out" && sha256sum --quiet -c "$here/POOLS.sha256")
echo 'Matched all exceptional orbits, incidence tables and primitive polynomial witnesses.'
