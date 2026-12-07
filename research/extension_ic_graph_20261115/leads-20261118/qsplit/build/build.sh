#!/usr/bin/env bash
# qsplit build: the fqkara build unchanged (quadtab_prepare, fqkara_prepare), then patch_qsplit.py and a third build (qsplit_prepare), one job.
# Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); fk=$(cd "$here/../../fqkara/build" && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98} CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target} CARGO_INCREMENTAL=0
SCRATCH="$SCRATCH" OUT="$OUT" bash "$fk/build.sh"
python3 -I "$here/patch_qsplit.py" "$SCRATCH/mini23"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/qsplit_prepare"
cmp -s "$OUT/fqkara_prepare" "$OUT/qsplit_prepare" && { echo "qsplit binary identical to fqkara: patch not applied"; exit 4; }
(cd "$SCRATCH/mini23" && sha256sum src/cryptanalysis/jv_sieve.rs)
sha256sum "$OUT/qsplit_prepare"
