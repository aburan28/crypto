#!/usr/bin/env bash
# fqkara build: the quadtab build unchanged (quadtab_prepare), then patch_fqkara.py and a second build (fqkara_prepare), one job.
# Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); qt=$(cd "$here/../../quadtab/build" && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98} CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target} CARGO_INCREMENTAL=0
SCRATCH="$SCRATCH" OUT="$OUT" bash "$qt/build.sh"
python3 -I "$here/patch_fqkara.py" "$SCRATCH/mini23"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/fqkara_prepare"
cmp -s "$OUT/quadtab_prepare" "$OUT/fqkara_prepare" && { echo "fqkara binary identical to quadtab: patch not applied"; exit 4; }
(cd "$SCRATCH/mini23" && sha256sum src/cryptanalysis/jv_cover.rs)
sha256sum "$OUT/fqkara_prepare"
