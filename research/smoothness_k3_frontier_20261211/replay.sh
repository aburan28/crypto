#!/usr/bin/env bash
# Run in the frontier directory. --finite verifies both lower-bound studies.
set -euo pipefail
export LC_ALL=C RUSTFLAGS="-C overflow-checks=yes"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
prev=../smoothness_k3_unrestricted_20261211
rust=(rustc --edition 2021 -O -C overflow-checks=yes)
for tool in check search read; do
    "${rust[@]}" --test "$tool.rs" -o "$work/$tool-test"
    "$work/$tool-test"
    "${rust[@]}" "$tool.rs" -o "$work/$tool"
done
"$work/check" > "$work/checks.txt"
cmp checks.txt "$work/checks.txt"
"$work/read" --table > "$work/frontier.tsv"
cmp frontier.tsv "$work/frontier.tsv"
echo "Matched deletion witnesses, both optima, mixed counts and cap table."
if [[ ${1:-} == --finite ]]; then
    (cd "$prev" && bash replay.sh --finite)
    exit 0
fi
out=${EXPORT_DIR:-$work/out}
mkdir -p "$out/base"
out=$(cd "$out" && pwd)
"$work/search" "$out" > "$work/run.txt"
cmp run.txt "$work/run.txt"
(cd "$prev" && EXPORT_DIR="$out/base" bash replay.sh)
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --manifest-path "$crate/Cargo.toml" --release --target-dir "$work/build"
for d in h6 h6b h8; do
    "$work/build/release/surface-sections" --k3-panel unrestricted \
        ../smoothness_k3_panel_20261211/traces "$out/$d" "$out/$d"
done > "$work/arithmetic.txt"
cmp arithmetic.txt "$work/arithmetic.txt"
for f in records/*.tsv records/*/*.tsv; do cmp "$f" "$out/${f#records/}"; done
echo "Matched the full height frontier, all signed words and primitive sections."
