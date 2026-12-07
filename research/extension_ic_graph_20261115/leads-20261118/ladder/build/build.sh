#!/usr/bin/env bash
# ladder build: the quadtab build unchanged, then the prepare driver with patch_ladder.py.
# Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); lane=$(cd "$here/.." && pwd); leads=$(cd "$lane/.." && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98}
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target}
export CARGO_INCREMENTAL=0
SCRATCH="$SCRATCH" OUT="$OUT" bash "$leads/quadtab/build/build.sh"
mkdir -p "$SCRATCH/ladder" "$SCRATCH/l1-steps-2-3"
python3 -I "$here/patch_ladder.py" "$leads/l1c1-cost/l1c1_cost.rs" "$SCRATCH/ladder/l1c1_cost_ladder.rs"
cp "$leads/l1-steps-2-3/ffield.rs" "$SCRATCH/l1-steps-2-3/ffield.rs"
sed -i "s#^path = \".*/l1c1_cost.rs\"#path = \"$SCRATCH/ladder/l1c1_cost_ladder.rs\"#" "$SCRATCH/mini23/Cargo.toml"
grep -q "^path = \"$SCRATCH/ladder/l1c1_cost_ladder.rs\"" "$SCRATCH/mini23/Cargo.toml" || { echo "Cargo.toml not re-pointed"; exit 5; }
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/ladder_prepare"
sha256sum "$SCRATCH/ladder/l1c1_cost_ladder.rs" "$OUT/ladder_prepare"
