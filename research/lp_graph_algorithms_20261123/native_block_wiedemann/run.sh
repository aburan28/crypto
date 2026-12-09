#!/usr/bin/env bash
# Link the exact production source without copying, patching or formatting it,
# then run its original in-file unit tests and the original integration test.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
rel="src/cryptanalysis/large_prime_graph/block_wiedemann.rs"
test -f "$root/$rel"
mkdir -p "$here/src/cryptanalysis/large_prime_graph"
ln -sfn "$root/$rel" "$here/$rel"
echo "Native source path (symlink resolves to the original production file):"
readlink -f "$here/$rel"
cargo test --manifest-path "$here/Cargo.toml" --release --lib -- --nocapture
cargo test --manifest-path "$here/Cargo.toml" --release --test block_wiedemann -- --nocapture
