#!/usr/bin/env bash
# lacscale build: the rankskip build unchanged (quadtab -> ladder -> rankskip_prepare), then patch_lacscale.py on
# src/run50/jv_sparse_kernel.rs and a third build (lacscale_prepare), one job.
# Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); rd=$(cd "$here/../../rankskip/build" && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98} CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target} CARGO_INCREMENTAL=0
SCRATCH="$SCRATCH" OUT="$OUT" bash "$rd/build.sh"
k="$SCRATCH/mini23/src/run50/jv_sparse_kernel.rs"
# The patch was developed and reviewed against this exact file (the ladder/rankskip build's sparse kernel).
[ "$(sha256sum < "$k" | cut -c1-64)" = 27c5b0114cea4c1f0c3782e0b8812fa00f42d60365643a72435bbc3bc9da7fbe ] || { echo "jv_sparse_kernel.rs differs from the reviewed input"; exit 6; }
python3 -I "$here/patch_lacscale.py" "$k"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/lacscale_prepare"
cmp -s "$OUT/rankskip_prepare" "$OUT/lacscale_prepare" && { echo "lacscale binary identical to rankskip: patch not applied"; exit 4; }
sha256sum "$k" "$OUT/rankskip_prepare" "$OUT/lacscale_prepare"
