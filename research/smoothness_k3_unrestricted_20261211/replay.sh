#!/usr/bin/env bash
# Run from this directory. The standalone proof uses only the signed atoms,
# tied minima, and the committed finite certificates.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
base=../smoothness_k3_dictionary_20261211
(cd "$base" && sha256sum --quiet -c SHA256SUMS)
rust=(rustc --edition 2021 -O -C overflow-checks=yes)
"${rust[@]}" check.rs -o "$work/check"
verify() {
    "$work/check" > "$work/checks.txt"
    cmp checks.txt "$work/checks.txt"
    echo "Matched independent enumeration and all exclusion witnesses."
}
if [[ ${1:-} == --finite ]]; then verify; exit 0; fi
"${rust[@]}" --test search.rs -o "$work/tests"
"$work/tests"
"${rust[@]}" search.rs -o "$work/search"
out=${EXPORT_DIR:-$work/out}
mkdir -p "$out/base"
out=$(cd "$out" && pwd)
# Independent checker and arithmetic use disjoint files.
verify &
proof=$!
"$work/search" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
(cd "$base" && EXPORT_DIR="$out/base" bash replay.sh)
wait "$proof"
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --release --target-dir "$work/build"
"$work/build/release/surface-sections" --k3-panel unrestricted \
    ../smoothness_k3_panel_20261211/traces "$out" "$out" > "$work/arithmetic.txt"
cmp arithmetic.txt "$work/arithmetic.txt"
for f in records/*; do cmp "$f" "$out/${f##*/}"; done
echo "Matched all unrestricted dictionaries, signed words and section witnesses."
