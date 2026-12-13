#!/usr/bin/env bash
# Run in the study directory. Optionally retain all full-size exports.
set -euo pipefail
export LC_ALL=C
here=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
crate=../smoothness_fp_20261205/native/surface-sections
previous=../smoothness_k3_panel_20261211
sha256sum --quiet -c SHA256SUMS
(cd "$previous" && sha256sum --quiet -c SHA256SUMS)
cargo test --release --manifest-path "$crate/Cargo.toml" --target-dir "$work/build"
cargo build --release --manifest-path "$crate/Cargo.toml" --target-dir "$work/build"
mkdir "$work/output"
"$work/build/release/surface-sections" --k3-panel cover "$previous/traces" "$work/output" > "$work/run.txt"
cmp run.txt "$work/run.txt"
for file in records/*.tsv; do
    cmp "$file" "$work/output/${file##*/}"
done
(cd "$work/output" && sha256sum --quiet -c "$here/EXPORTS.sha256")
if [[ -n ${EXPORT_DIR:-} ]]; then
    mkdir -p "$EXPORT_DIR"
    cp "$work/output"/*.tsv "$EXPORT_DIR/"
fi
echo "Matched the eight covering certificates, all shortest words and the primitive sections."
