#!/usr/bin/env bash
# relroots build: l1c1-cost's frozen assembly (fetch, assemble, counted overlay, Cargo.toml) unchanged,
# then patch_relroots.py, then the frozen-configuration binary (no `counted` feature), one job.
# Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
lane=$(cd "$here/../../l1c1-cost" && pwd)
steps=$(cd "$lane/../l1-steps-2-3" && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98} CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target} CARGO_INCREMENTAL=0
SCRATCH="$SCRATCH" bash "$steps/build/fetch.sh"
python3 -I "$steps/build/assemble.py" "$SCRATCH"
python3 -I "$lane/build/overlay_counted.py" "$SCRATCH"
python3 -I "$here/patch_relroots.py" "$SCRATCH"
sed "s#LANE#$lane#g" "$lane/build/Cargo.toml.in" > "$SCRATCH/mini23/Cargo.toml"
cp "$steps/build/Cargo.lock" "$SCRATCH/mini23/Cargo.lock"
mkdir -p "$OUT"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/relroots_prepare"
cd "$SCRATCH/mini23"
sha256sum src/cryptanalysis/jv_sieve.rs src/cryptanalysis/jv_sieve_two_large_prime.rs src/run50/jv_extension_deferred_pair_dlp.rs Cargo.toml Cargo.lock
sha256sum "$OUT/relroots_prepare"
