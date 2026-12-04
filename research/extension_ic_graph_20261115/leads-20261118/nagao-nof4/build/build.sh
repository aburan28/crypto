#!/usr/bin/env bash
# nagao-nof4 build (DRAFT, not frozen; PROTOCOL.md section 3). The l1c1-cost frozen tree, assembled from
# commits by the committed l1-steps-2-3 tooling and the l1c1-cost overlay (no scratch tree), then the
# nine nagao-nof4 patches on src/cryptanalysis/f4_fp.rs only, then three builds, one job at a time:
#   OUT/nof4_counted  counted linear stage (--features counted): counted arms A, B, C (HOOKS=1)
#   OUT/nof4_wall     frozen linear stage: wall arms (HOOKS=0)
#   OUT/nof4_counted_ladder  counted, driver through ../ladder/build/patch_ladder.py: ladder strata
# Every behaviour change is behind an environment flag (F4_PRUNE, F4_PRUNE_CHECK, F4_PRUNE_SEED,
# F4_PRUNE_SHADOW, F4_BASIS_HASH, F4_BACKSKIP); with none set the binaries are the l1c1-cost ones in
# behaviour (gate PC0). Usage: SCRATCH=/dir OUT=/dir build.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
lane=$(cd "$here/.." && pwd)
l1c1=$(cd "$lane/../l1c1-cost" && pwd)
steps=$(cd "$lane/../l1-steps-2-3" && pwd)
: "${SCRATCH:?set SCRATCH}" "${OUT:?set OUT}"
export RUSTUP_TOOLCHAIN=${RUSTUP_TOOLCHAIN:-1.98}
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$SCRATCH/cargo-target}
export CARGO_INCREMENTAL=0
avail=$(df --output=avail -BM / | tail -1 | tr -dc 0-9)
if [ "$avail" -lt 1000 ]; then echo "refusing to build: ${avail}M free on /"; exit 3; fi
SCRATCH="$SCRATCH" bash "$steps/build/fetch.sh"
python3 -I "$steps/build/assemble.py" "$SCRATCH"
python3 -I "$l1c1/build/overlay_counted.py" "$SCRATCH"
# the bin is the committed, frozen l1c1-cost driver (2cac7460...), unpatched
sed "s#LANE#$l1c1#g" "$l1c1/build/Cargo.toml.in" > "$SCRATCH/mini23/Cargo.toml"
cp "$steps/build/Cargo.lock" "$SCRATCH/mini23/Cargo.lock"
F="$SCRATCH/mini23/src/cryptanalysis/f4_fp.rs"
# the patches were reviewed against this file (l1c1-cost runs/build.log line 9)
[ "$(sha256sum < "$F" | cut -c1-64)" = bcb86ec1a91caa1473070320638670398504109073d1e3cc1870b3529397dcc2 ] || { echo "f4_fp.rs differs from the l1c1-cost input"; exit 6; }
for p in stepstat prune prune_diag prune_done prune_redo backskip spancheck shadow backskip_only; do
  python3 -I "$here/patches/$p.py" "$F" > /dev/null || { echo "patch $p failed"; exit 7; }
done
mkdir -p "$OUT"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins 2>&1 | grep -E "^(error|warning: unused)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/nof4_wall"
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins --features counted 2>&1 | grep -E "^(error|warning: unused)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/nof4_counted"
cmp -s "$OUT/nof4_wall" "$OUT/nof4_counted" && { echo "wall and counted binaries are identical: overlay not applied"; exit 4; }
# ladder strata: the same tree with the driver passed through the committed ../ladder/build/patch_ladder.py
# (domain p <= 2039; it changes nothing else the arm subcommand reads), counted build only
leads=$(cd "$lane/.." && pwd); mkdir -p "$SCRATCH/ladder" "$SCRATCH/l1-steps-2-3"
python3 -I "$leads/ladder/build/patch_ladder.py" "$l1c1/l1c1_cost.rs" "$SCRATCH/ladder/l1c1_cost_ladder.rs" > /dev/null
cp "$steps/ffield.rs" "$SCRATCH/l1-steps-2-3/ffield.rs"
cp "$SCRATCH/mini23/Cargo.toml" "$SCRATCH/Cargo.toml.frozen"
sed -i "s#^path = \".*/l1c1_cost.rs\"#path = \"$SCRATCH/ladder/l1c1_cost_ladder.rs\"#" "$SCRATCH/mini23/Cargo.toml"
grep -q "^path = \"$SCRATCH/ladder/l1c1_cost_ladder.rs\"" "$SCRATCH/mini23/Cargo.toml" || { echo "Cargo.toml not re-pointed"; exit 5; }
(cd "$SCRATCH/mini23" && cargo build --offline --locked --release -j 1 --bins --features counted 2>&1 | grep -E "^(error|warning: unused)|^\s+-->|Finished|error\[" | head -80)
cp "$CARGO_TARGET_DIR/release/l1c1_cost" "$OUT/nof4_counted_ladder"
cp "$SCRATCH/Cargo.toml.frozen" "$SCRATCH/mini23/Cargo.toml"
cd "$SCRATCH/mini23"
sha256sum src/cryptanalysis/*.rs src/cryptanalysis/f4_fp/*.rs src/prime_hyperelliptic/*.rs src/run50/*.rs src/lib.rs Cargo.toml Cargo.lock
sha256sum "$l1c1/l1c1_cost.rs" "$SCRATCH/ladder/l1c1_cost_ladder.rs" "$here"/patches/*.py
sha256sum "$OUT/nof4_wall" "$OUT/nof4_counted" "$OUT/nof4_counted_ladder"
rustc --version; cargo --version
