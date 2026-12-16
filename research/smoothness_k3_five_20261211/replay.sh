#!/usr/bin/env bash
# Run in this study directory. The finite check assumes the #7855 lower
# bound and the complete #7848 minimum labels and original atoms.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
here=$PWD
sha256sum --quiet -c SHA256SUMS
(cd ../smoothness_k3_dictionary_20261211 && sha256sum --quiet -c SHA256SUMS)
prev=../smoothness_k3_frontier_20261211
rust=(rustc --edition 2021 -O -C overflow-checks=yes)
for tool in check search; do
    "${rust[@]}" --test "$tool.rs" -o "$work/$tool-test"
    "$work/$tool-test"
    "${rust[@]}" "$tool.rs" -o "$work/$tool"
done
"$work/check" "$work" > "$work/checks.txt"
cmp checks.txt "$work/checks.txt"
(cd "$work" && sha256sum --quiet -c "$here/PROJECTED.sha256")
echo "Matched all projected sets, all winners, every mixed and repeat count and both extremal tables."
if [[ ${1:-} == --finite ]]; then exit 0; fi
out=${EXPORT_DIR:-$work/out}
mkdir -p "$out/base"
out=$(cd "$out" && pwd)
"$work/search" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
cmp "$work/projected.bin" "$out/projected.bin"
(cd "$prev" && EXPORT_DIR="$out/base" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --release --target-dir "$work/build"
for tag in min max; do
    # The native command reads all four fixtures. Reuse #7852 for the three
    # untouched fixtures, keeping only the fixture-4 transcript here.
    for id in 5 7 8; do
        cp ../smoothness_k3_unrestricted_20261211/records/{gens,lookup}-$id.tsv "$out/$tag/"
    done
    "$work/build/release/surface-sections" --k3-panel unrestricted \
        ../smoothness_k3_panel_20261211/traces "$out/$tag" "$out/$tag" | grep 'UNRESTRICTED id=4 '
done > "$work/arithmetic.txt"
cmp arithmetic.txt "$work/arithmetic.txt"
for f in records/*.tsv records/*/*.tsv; do cmp "$f" "$out/${f#records/}"; done
echo "Matched both extremal dictionaries, signed words and primitive sections."
