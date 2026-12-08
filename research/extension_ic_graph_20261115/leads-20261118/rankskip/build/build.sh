#!/usr/bin/env bash
# rankskip build: the ladder build unchanged (ladder_prepare), then patch_rankskip.py and a second build (rankskip_prepare), one job.
# Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); ld=$(cd "$here/../../ladder/build" && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98} CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target} CARGO_INCREMENTAL=0
SCRATCH="$SCRATCH" OUT="$OUT" bash "$ld/build.sh"
python3 -I "$here/patch_rankskip.py" "$SCRATCH/mini23"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/rankskip_prepare"
cmp -s "$OUT/ladder_prepare" "$OUT/rankskip_prepare" && { echo "rankskip binary identical to ladder: patch not applied"; exit 4; }
(cd "$SCRATCH/mini23" && sha256sum src/run50/jv_sparse_collection_rank.rs)
sha256sum "$OUT/rankskip_prepare"
